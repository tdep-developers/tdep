module lo_polariton_selfenergy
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
public :: lo_polariton_gf

type lo_polariton_gf
    ! how many frequencies
    integer :: n_energy = -lo_hugeint
    ! number of bands
    integer :: n_mode = -lo_hugeint
    ! energy axis for the self-energy
    real(r8), dimension(:), allocatable :: energy_axis
    ! Imaginary part of self energy (energy,mode)
    real(r8), dimension(:, :), allocatable :: im_3ph, im_iso, im_dielectric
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
    !real(r8), dimension(:), allocatable :: im_selfenergy_at_omega
    !real(r8), dimension(:), allocatable :: re_selfenergy_at_omega

    ! Helper quantities for the purely polariton part of the self-energy
    complex(r8), dimension(:,:), allocatable :: gamma_U,gamma_iU
    complex(r8), dimension(:,:), allocatable :: gamma_V,gamma_iV

    !real(r8), dimension(:,:), allocatable :: im_polariton,re_polariton



    contains
        procedure :: init
        !procedure :: qindependent_selfenergy
end type

! interface
!     module subroutine qindependent_selfenergy(gf,qp,dr,uc,fc,fct,di,tmr,mw,mem,verbosity)
!         class(lo_polariton_greensfunction), intent(inout) :: gf
!         class(lo_qpoint_mesh), intent(in) :: qp
!         type(lo_polariton_dispersions), intent(in) :: dr
!         type(lo_crystalstructure), intent(in) :: uc
!         type(lo_forceconstant_secondorder), intent(inout) :: fc
!         type(lo_forceconstant_thirdorder), intent(in) :: fct
!         type(lo_dielectric_tensor), intent(in) :: di
!         type(lo_timer), intent(inout) :: tmr
!         type(lo_mpi_helper), intent(inout) :: mw
!         type(lo_mem_helper), intent(inout) :: mem
!         integer, intent(in) :: verbosity
!     end subroutine
!     module subroutine add_polariton_part(gf,qpoint,polariton_cutoff,polariton,mw,mem)
!         class(lo_polariton_greensfunction), intent(inout) :: gf
!         class(lo_qpoint), intent(in) :: qpoint
!         real(r8), intent(in) :: polariton_cutoff
!         type(lo_polariton_qpoint), intent(in) :: polariton
!         type(lo_mpi_helper), intent(inout) :: mw
!         type(lo_mem_helper), intent(inout) :: mem
!     end subroutine
! end interface

interface
    module subroutine dielectric_selfenergy(gf,qp,dr,uc,fc,di,tmr,mw,mem,verbosity)
        !> polariton greensfunction
        class(lo_polariton_gf), intent(inout) :: gf
        !> qpoint mesh
        class(lo_qpoint_mesh), intent(in) :: qp
        !> polariton dispersions
        type(lo_polariton_dispersions), intent(in) :: dr
        !> crystal structure
        type(lo_crystalstructure), intent(in) :: uc
        !> second order forceconstant
        type(lo_forceconstant_secondorder), intent(inout) :: fc
        !> dielectric interactions
        type(lo_dielectric_tensor), intent(in) :: di
        !> timer
        type(lo_timer), intent(inout) :: tmr
        !> MPI communicator
        type(lo_mpi_helper), intent(inout) :: mw
        !> Memory tracker
        type(lo_mem_helper), intent(inout) :: mem
        !> how much to talk
        integer, intent(in) :: verbosity
    end subroutine
end interface

contains

!> initialize things
subroutine init(gf,opts,qpoint, wp, uc, fc, fct, fcf, qp, pdr, tmr, mw, mem, verbosity)
    !> polariton greensfunction
    class(lo_polariton_gf), intent(inout) :: gf
    !> all the settings
    type(lo_opts), intent(in) :: opts
    !> qpoint of interest
    class(lo_qpoint), intent(in) :: qpoint
    !> harmonic polariton at this q-point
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

    type(lo_quasiparticle_matrix_element_helper) :: sr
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
    gf%integrationtype = opts%integrationtype       ! How are we supposed to integrate?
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

    if ( opts%diagonal ) then
        allocate(gf%re_3ph(gf%n_energy,gf%n_mode))
        allocate(gf%re_4ph(gf%n_energy,gf%n_mode))
        allocate(gf%im_3ph(gf%n_energy,gf%n_mode))
        allocate(gf%im_iso(gf%n_energy,gf%n_mode))
        allocate(gf%im_dielectric(gf%n_energy,gf%n_mode))
        allocate(gf%im_3ph_nd(1,1,1))
        gf%re_3ph=0.0_r8
        gf%re_4ph=0.0_r8
        gf%im_3ph=0.0_r8
        gf%im_iso=0.0_r8
        gf%im_3ph_nd=-lo_huge
    else
        call lo_stop_gracefully(['TBD, will fix at some point'],lo_exitcode_param,__FILE__,__LINE__)
    endif

    ! And perhaps the matrices needed to wiggle the self-energy around a bit.
    ! Might need more of them here eventually?
    allocate(gf%gamma_U(gf%n_mode,gf%n_mode))
    allocate(gf%gamma_iU(gf%n_mode,gf%n_mode))
    allocate(gf%gamma_V(gf%n_mode+1,gf%n_mode))
    allocate(gf%gamma_iV(gf%n_mode+1,gf%n_mode))

    gf%gamma_U=wp%U
    gf%gamma_iU=wp%iU
    gf%gamma_V=wp%V
    gf%gamma_iV=wp%iV

    ! Get scattering rates/three-phonon matrix elements?
    call sr%generate_polariton(qpoint, wp, qp, pdr, uc, fc, fct, &
    gf%isotope_scattering,gf%thirdorder_scattering,.true.,gf%closedgrid, gf%integrationtype,&
    tmr, mw, mem, verbosity)

    call lo_imaginary_isotope_selfenergy(sr,qp,&
        gf%smearing_prefactor,gf%integrationtype,&
        gf%energy_axis, gf%im_iso, &
        mw, tmr, mem, verbosity)

    call lo_imaginary_threebody_selfenergy(sr, qp,&
        gf%integrationtype,gf%temperature, gf%diagonal, gf%smearing_prefactor, &
        gf%energy_axis, gf%im_3ph, gf%im_3ph_nd, &
        mw, tmr, mem, verbosity)



    call kktransform_im_to_re(gf%energy_axis,gf%im_3ph,gf%re_3ph,mw,mem)

    do i=1,gf%n_mode
        gf%re_3ph(:,i)=gf%re_3ph(:,i)-gf%re_3ph(1,i)
    enddo

    call sr%destroy()

end subroutine

end module
