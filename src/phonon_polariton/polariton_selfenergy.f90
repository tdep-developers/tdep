module polariton_selfenergy
use konstanter, only: r8, i8, lo_iou, lo_sqtol, lo_twopi, lo_pi, lo_tol, lo_huge, lo_hugeint, lo_freqtol, lo_imag, lo_degenvector, lo_status, &
                      lo_frequency_Hartree_to_THz, lo_exitcode_symmetry, lo_exitcode_param, lo_kappa_au_to_SI, lo_kb_hartree, &
                      lo_A_to_bohr, lo_frequency_THz_to_Hartree, lo_tiny
use gottochblandat, only: walltime, lo_progressbar_init, lo_progressbar, lo_lorentz, lo_trapezoid_integration, &
                          lo_linear_interpolation, lo_trueNtimes, lo_gauss, tochar, lo_planck, lo_linspace, &
                          lo_put_function_on_new_axis, lo_looptimer, lo_chop, lo_mean, lo_sqnorm, lo_outerproduct, &
                          lo_harmonic_oscillator_cv, open_file, lo_flattentensor, lo_unflatten_2tensor, &
                          lo_clean_fractional_coordinates, lo_invert3x3matrix, lo_permutations
use mpi_wrappers, only: lo_mpi_helper, lo_stop_gracefully
use lo_memtracker, only: lo_mem_helper
use lo_timetracker, only: lo_timer
use type_crystalstructure, only: lo_crystalstructure
use type_symmetryoperation, only: lo_operate_on_vector, lo_expandoperation_pair
use type_forceconstant_secondorder, only: lo_forceconstant_secondorder
use type_forceconstant_thirdorder, only: lo_forceconstant_thirdorder
use type_forceconstant_fourthorder, only: lo_forceconstant_fourthorder
use lo_dielectric_interaction, only: lo_dielectric_tensor
use type_qpointmesh, only: lo_qpoint_mesh, lo_qpoint, lo_LV_tetrahedron_weights, lo_get_small_group_of_qpoint
use type_phonon_dispersions, only: lo_phonon_dispersions, lo_phonon_dispersions_qpoint
use lo_phonon_bandstructure_on_path, only: lo_phonon_bandstructure
use type_phonon_dos, only: lo_phonon_dos
use hdf5_wrappers, only: lo_hdf5_helper
use fftw_wrappers, only: lo_convolution, lo_fft, lo_ifft, lo_abcd_convolution
use type_blas_lapack_wrappers, only: lo_gemm

use options, only: lo_opts

use lineshape_helper, only: evaluate_spectral_function, taperfn_im, gaussian_smear_spectral_function, &
                            lo_spectralfunction_helper, index_on_grid, find_spectral_function_max_and_fwhm, integrate_spectral_function, &
                            lo_convolution_helper, gaussian_smear_distribution, kktransform_im_to_re,&
                            ensure_degeneracy
use lo_polariton_dispersion_relations, only: lo_polariton_dispersions,lo_polariton_qpoint,lo_photon_qpoint
use lo_nbody_kinematics, only: lo_imaginary_threebody_selfenergy,lo_imaginary_isotope_selfenergy
use lo_quasiparticle_matrix_elements, only: lo_quasiparticle_matrix_element_helper

implicit none
private
public :: lo_polariton_greensfunction

type lo_polariton_greensfunction
    ! how many frequencies
    integer :: n_energy = -lo_hugeint
    ! number of bands
    integer :: n_mode = -lo_hugeint
    ! energy axis for the self-energy
    real(r8), dimension(:), allocatable :: energy_axis
    ! Imaginary part of self energy (energy,mode)
    real(r8), dimension(:, :), allocatable :: im_3ph, im_iso
    !> Non-diagonal threephonon self-energy (energy,mode,mode)
    real(r8), dimension(:, :, :), allocatable :: im_3ph_nd
    ! Real part of self energy (energy,mode)
    real(r8), dimension(:, :), allocatable :: re_3ph, re_4ph
    !> Direction of probe
    real(r8), dimension(3) :: qdir=-lo_huge
    ! Smearing parameters
    real(r8) :: smearing_prefactor = -lo_huge
    ! some options
    logical :: isotope_scattering = .false.
    logical :: thirdorder_scattering = .false.
    logical :: fourthorder_scattering = .false.
    logical :: diagonal = .false.
    logical :: skipsym = .false.
    logical :: closedgrid =.false.
    real(r8) :: temperature = -lo_huge
    integer :: integrationtype = -lo_hugeint


    ! auxiliary information about lineshapes:

    !> peak location:
    real(r8), dimension(:), allocatable :: xmid
    !> left fwhm:
    real(r8), dimension(:), allocatable :: xlo
    !> right fwhm:
    real(r8), dimension(:), allocatable :: xhi
    !> scaling factor to get proper normalization
    real(r8), dimension(:), allocatable :: scalingfactor

    ! Additional information at harmonic frequencies
    real(r8), dimension(:), allocatable :: im_selfenergy_at_omega
    real(r8), dimension(:), allocatable :: re_selfenergy_at_omega

    ! Helper quantities for the purely polariton part of the self-energy
    complex(r8), dimension(:,:), allocatable :: gamma_U,gamma_iU
    real(r8), dimension(:,:), allocatable :: im_polariton,re_polariton
    contains
        procedure :: init
        procedure :: generate
        procedure :: qindependent_selfenergy
end type

interface
    module subroutine qindependent_selfenergy(gf,qp,dr,uc,fc,fct,di,tmr,mw,mem,verbosity)
        class(lo_polariton_greensfunction), intent(inout) :: gf
        class(lo_qpoint_mesh), intent(in) :: qp
        type(lo_polariton_dispersions), intent(in) :: dr
        type(lo_crystalstructure), intent(in) :: uc
        type(lo_forceconstant_secondorder), intent(inout) :: fc
        type(lo_forceconstant_thirdorder), intent(in) :: fct
        type(lo_dielectric_tensor), intent(in) :: di
        type(lo_timer), intent(inout) :: tmr
        type(lo_mpi_helper), intent(inout) :: mw
        type(lo_mem_helper), intent(inout) :: mem
        integer, intent(in) :: verbosity
    end subroutine
    module subroutine add_polariton_part(gf,qpoint,polariton_cutoff,polariton,mw,mem)
        class(lo_polariton_greensfunction), intent(inout) :: gf
        class(lo_qpoint), intent(in) :: qpoint
        real(r8), intent(in) :: polariton_cutoff
        type(lo_polariton_qpoint), intent(in) :: polariton
        type(lo_mpi_helper), intent(inout) :: mw
        type(lo_mem_helper), intent(inout) :: mem
    end subroutine
end interface

contains

!> initialize things
subroutine init(gf,uc,opts,verbosity)
    !> polariton greensfunction
    class(lo_polariton_greensfunction), intent(inout) :: gf
    !> structure
    type(lo_crystalstructure), intent(in) :: uc
    !> all settings
    type(lo_opts), intent(in) :: opts
    !> talk a lot
    integer, intent(in) :: verbosity

    integer :: i

    ! How to integrate
    gf%integrationtype = opts%integrationtype
    ! Number of points on the energy axis
    gf%n_energy = opts%nf
    gf%n_mode =  uc%na*3 + 2                        ! Number of modes
    gf%smearing_prefactor = opts%sigma              ! Adjustment of default smearing parameter
    gf%isotope_scattering = opts%isotopescattering  ! include isotope scattering?
    gf%thirdorder_scattering = opts%thirdorder      ! include threephonon term?
    gf%fourthorder_scattering = opts%fourthorder    ! include fourphonon term?
    gf%diagonal = opts%diagonal                     ! calculate only the diagonal part of the self-energy
    gf%closedgrid = opts%grid                       ! Are we working on a closed grid?
    gf%integrationtype = opts%integrationtype      ! How are we supposed to integrate?
    gf%temperature = opts%temperature

    ! Make sure we know exactly when to skip symmetry
    ! things. For now we don't bother with symmetry.
    gf%skipsym=.true.
    ! Make space for all the necessary arrays
    allocate (gf%energy_axis(gf%n_energy))
    gf%energy_axis = 0.0_r8

    ! Get the energy range
    call lo_linspace(0.0_r8, opts%maxf, gf%energy_axis)

    ! Now things should be clean and nice. Maybe say what we are about to do?
    if (verbosity .gt. 1) then
        write(*,*) ''
        write(*,*) 'Setting up calculation of polariton Greens function:'
        write (*, *) '                  temperature: ', tochar(gf%temperature), ' K'
        write (*, *) '                     N energy:', gf%n_energy
        write (*, *) '           isotope scattering:', gf%isotope_scattering
        write (*, *) '        three-body scattering:', gf%thirdorder_scattering
        write (*, *) '         four-body scattering:', gf%fourthorder_scattering
    end if

    ! And some space for auxiliary information
    allocate (gf%xmid(gf%n_mode))
    allocate (gf%xlo(gf%n_mode))
    allocate (gf%xhi(gf%n_mode))
    allocate (gf%scalingfactor(gf%n_mode))
    gf%xmid = 0.0_r8
    gf%xlo = 0.0_r8
    gf%xhi = 0.0_r8
    gf%scalingfactor = 0.0_r8

    allocate(gf%im_selfenergy_at_omega(gf%n_mode))
    allocate(gf%re_selfenergy_at_omega(gf%n_mode))
    gf%im_selfenergy_at_omega=0.0_r8
    gf%re_selfenergy_at_omega=0.0_r8

    if ( opts%diagonal ) then
        allocate(gf%re_3ph(gf%n_energy,gf%n_mode))
        allocate(gf%re_4ph(gf%n_energy,gf%n_mode))
        allocate(gf%im_3ph(gf%n_energy,gf%n_mode))
        allocate(gf%im_iso(gf%n_energy,gf%n_mode))
        allocate(gf%im_3ph_nd(1,1,1))
        gf%re_3ph=0.0_r8
        gf%re_4ph=0.0_r8
        gf%im_3ph=0.0_r8
        gf%im_iso=0.0_r8
        gf%im_3ph_nd=-lo_huge
    else
        call lo_stop_gracefully(['TBD, will fix at some point'],lo_exitcode_param,__FILE__,__LINE__)
    endif
end subroutine

!> calculate the polariton greens function for a single q-point
subroutine generate(gf,qpoint, wp, uc, fc, fct, fcf, qp, dr, pdr, tmr, mw, mem, verbosity)
    !> polariton greensfunction
    class(lo_polariton_greensfunction), intent(inout) :: gf
    !> qpoint of interest
    class(lo_qpoint), intent(in) :: qpoint
    !> harmonic properties at this q-point
    type(lo_polariton_qpoint), intent(in) :: wp
    !> crystal structure
    type(lo_crystalstructure), intent(in) :: uc
    !> second order force constant
    type(lo_forceconstant_secondorder), intent(inout) :: fc
    !> third order force constant
    type(lo_forceconstant_thirdorder), intent(in) :: fct
    !> fourth order force constant
    type(lo_forceconstant_fourthorder), intent(in) :: fcf
    !> q-point mesh
    class(lo_qpoint_mesh), intent(in) :: qp
    !> bare phonon properties on this mesh
    type(lo_phonon_dispersions), intent(in) :: dr
    !> polariton properties on this mesh
    type(lo_polariton_dispersions), intent(in) :: pdr
    !> timer (start and stop outside this routine)
    type(lo_timer), intent(inout) :: tmr
    !> MPI communicator
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem
    !> talk a lot
    integer, intent(in) :: verbosity

    ! phonon-phonon and isotope matrix elements
    type(lo_quasiparticle_matrix_element_helper) :: sr

    reinit: block
        gf%xmid = 0.0_r8
        gf%xlo = 0.0_r8
        gf%xhi = 0.0_r8
        gf%scalingfactor = 0.0_r8
        gf%im_selfenergy_at_omega=0.0_r8
        gf%re_selfenergy_at_omega=0.0_r8
        if ( gf%diagonal ) then
            gf%re_3ph=0.0_r8

            gf%re_4ph=0.0_r8
            gf%im_3ph=0.0_r8
            gf%im_iso=0.0_r8
            gf%im_3ph_nd=-lo_huge
            gf%im_polariton=0.0_r8
        else
            call lo_stop_gracefully(['TBD, will fix at some point'],lo_exitcode_param,__FILE__,__LINE__)
        endif
    end block reinit

    ! Get scattering rates/three-phonon matrix elements?
    call sr%generate_polariton(qpoint, wp, qp, pdr, uc, fc, fct, &
    gf%isotope_scattering,gf%thirdorder_scattering,.true.,gf%closedgrid, gf%integrationtype,&
    tmr, mw, mem, verbosity)

    ! Get the isotope self-energy
    if ( gf%isotope_scattering ) then
        call lo_imaginary_isotope_selfenergy(sr,qp,&
        gf%smearing_prefactor,gf%integrationtype,&
        gf%energy_axis, gf%im_iso, &
        mw, tmr, mem, verbosity)
    endif

    ! Get the three-body self-energy?
    if ( gf%thirdorder_scattering ) then
        ! Get the three-body selfenergy whichever way
        call lo_imaginary_threebody_selfenergy(sr, qp,&
            gf%integrationtype,gf%temperature, gf%diagonal, gf%smearing_prefactor, &
            gf%energy_axis, gf%im_3ph, gf%im_3ph_nd, &
            mw, tmr, mem, verbosity)

        ! call add_polariton_part(gf, qpoint, fc%loto%polariton_qmax, wp, mw, mem)

        ! KK-transform
        call kktransform_im_to_re(gf%energy_axis,gf%im_3ph,gf%re_3ph,mw,mem)
    endif

    ! Normalize the spectral functions
    normalize: block
        real(r8), parameter :: integraltol = 1E-13_r8
        real(r8), dimension(:), allocatable :: yim, yre, ysf
        real(r8) :: f0, f1, f2
        integer :: imode

        call mem%allocate(yim, gf%n_energy, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(yre, gf%n_energy, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(ysf, gf%n_energy, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        yim = 0.0_r8
        yre = 0.0_r8
        ysf = 0.0_r8

        gf%scalingfactor = 0.0_r8
        gf%xmid = 0.0_r8
        gf%xlo = 0.0_r8
        gf%xhi = 0.0_r8
        do imode = 1, pdr%n_mode
            if (wp%omega(imode) .lt. lo_freqtol) cycle
            if (mod(imode, mw%n) .ne. mw%r) cycle

            ! Evaluate rough spectral function
            yim = gf%im_3ph(:, imode) + gf%im_iso(:, imode)
            yre = gf%re_3ph(:, imode) + gf%re_4ph(:, imode)

            ! Safeguard for polaritons of really high frequency?
            f0=sum(yim)/gf%n_energy
            if ( f0 .lt. lo_freqtol ) then
                yim=max(yim,gf%energy_axis(2))
            endif

            ! Probably need some special treatment when polaritons have
            ! stupid high frequency!
            if ( wp%omega(imode) .gt. 2*dr%omega_max ) then
                ! Too high energy to realistically care about.
                gf%scalingfactor(imode)=-1.0_r8
            else
                ! Normal case, well-defined with reasonable energy
                call evaluate_spectral_function(gf%energy_axis, yim, yre, wp%omega(imode), ysf)
                ! Find peaks in the spectral function
                call find_spectral_function_max_and_fwhm(wp%omega(imode), dr%omega_max, gf%energy_axis, yim, yre, gf%xmid(imode), gf%xlo(imode), gf%xhi(imode))
                ! Integrate every which way to get normalization.
                call integrate_spectral_function(gf%energy_axis, wp%omega(imode), yim, yre, gf%xmid(imode), gf%xlo(imode), gf%xhi(imode), &
                                                 1.0_r8, gf%temperature, integraltol, f0, f1, f2)
                gf%scalingfactor(imode) = 1.0_r8/f0
            endif
        end do
        call mw%allreduce('sum', gf%scalingfactor)
        call mw%allreduce('sum', gf%xmid)
        call mw%allreduce('sum', gf%xhi)
        call mw%allreduce('sum', gf%xlo)

        call mem%deallocate(yim, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%deallocate(yre, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%deallocate(ysf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    end block normalize
    call tmr%tock('spectral function normalization')

    ! Sometimes it makes sense to report the imaginary self-energy
    ! at the bare frequencies!
    values_at_omega: block
        integer :: i
        real(r8) :: f0

        do i=1,gf%n_mode
            if ( wp%omega(i) .lt. lo_freqtol ) cycle
            f0=lo_linear_interpolation(gf%energy_axis,gf%im_3ph(:,i),wp%omega(i),lo_freqtol)
            gf%im_selfenergy_at_omega(i)=f0
        enddo

    end block values_at_omega

    ! Some cleanup
    call sr%destroy()
end subroutine

end module
