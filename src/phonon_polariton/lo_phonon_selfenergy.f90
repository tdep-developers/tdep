module lo_phonon_selfenergy
use konstanter, only: r8, i8, lo_iou, lo_sqtol, lo_twopi, lo_pi, lo_tol, lo_huge, lo_hugeint, lo_freqtol, lo_imag, lo_degenvector, lo_status, &
                      lo_frequency_Hartree_to_THz, lo_exitcode_symmetry, lo_exitcode_param, lo_kappa_au_to_SI, lo_kb_hartree, &
                      lo_A_to_bohr, lo_frequency_THz_to_Hartree
use gottochblandat, only: walltime, lo_progressbar_init, lo_progressbar, lo_lorentz, lo_trapezoid_integration, &
                          lo_linear_interpolation, lo_trueNtimes, lo_gauss, tochar, lo_planck, lo_linspace, &
                          lo_put_function_on_new_axis, lo_looptimer, lo_chop, lo_mean, lo_sqnorm, lo_outerproduct, &
                          lo_harmonic_oscillator_cv, open_file, lo_flattentensor, lo_unflatten_2tensor, &
                          lo_clean_fractional_coordinates, lo_outerproduct, lo_symmetric_eigensystem_3x3matrix, lo_invert3x3matrix
use mpi_wrappers, only: lo_mpi_helper, lo_stop_gracefully
use lo_memtracker, only: lo_mem_helper
use lo_timetracker, only: lo_timer
use type_crystalstructure, only: lo_crystalstructure
use type_symmetryoperation, only: lo_operate_on_vector, lo_expandoperation_pair
use type_forceconstant_secondorder, only: lo_forceconstant_secondorder
use type_forceconstant_thirdorder, only: lo_forceconstant_thirdorder
use type_forceconstant_fourthorder, only: lo_forceconstant_fourthorder
use type_qpointmesh, only: lo_qpoint_mesh, lo_qpoint, lo_LV_tetrahedron_weights, lo_get_small_group_of_qpoint
use type_phonon_dispersions, only: lo_phonon_dispersions, lo_phonon_dispersions_qpoint
use lo_phonon_bandstructure_on_path, only: lo_phonon_bandstructure
use type_phonon_dos, only: lo_phonon_dos
use hdf5_wrappers, only: lo_hdf5_helper
use fftw_wrappers, only: lo_convolution, lo_fft, lo_ifft, lo_abcd_convolution

use options, only: lo_opts
!use scatteringrates, only: lo_listofscatteringrates
use lineshape_helper, only: evaluate_spectral_function, taperfn_im, gaussian_smear_spectral_function, &
                            lo_spectralfunction_helper, index_on_grid, find_spectral_function_max_and_fwhm, integrate_spectral_function, &
                            lo_convolution_helper, gaussian_smear_distribution
use type_blas_lapack_wrappers, only: lo_gemm
use lo_polariton_dispersion_relations, only: lo_photon_qpoint
implicit none

private
public :: lo_phonon_gf

!> place to hold all the self-energy stuff, for a single q-point
type lo_phonon_gf
    ! how many frequencies
    integer :: n_energy = -lo_hugeint
    ! number of bands
    integer :: n_mode = -lo_hugeint
    ! energy axis for the self-energy
    real(r8), dimension(:), allocatable :: energy_axis
    ! Imaginary part of self energy (energy,mode)
    real(r8), dimension(:, :), allocatable :: im_3ph, im_iso
    ! Real part of self energy (energy,mode)
    real(r8), dimension(:, :), allocatable :: re_3ph, re_4ph
    !> Direction of probe
    real(r8), dimension(3) :: qdir
    ! Smearing parameters
    real(r8) :: smearing_prefactor = -lo_huge
    ! integrationtype
    integer :: integrationtype = -lo_hugeint
    ! some options
    logical :: isotope_scattering = .false.
    logical :: thirdorder_scattering = .false.
    logical :: fourthorder_scattering = .false.
    logical :: diagonal = .false.
    logical :: skipsym = .false.
    ! auxiliary information about lineshapes:
    !> peak location:
    real(r8), dimension(:), allocatable :: xmid
    !> left fwhm:
    real(r8), dimension(:), allocatable :: xlo
    !> right fwhm:
    real(r8), dimension(:), allocatable :: xhi
    !> scaling factor to get proper normalization
    real(r8), dimension(:), allocatable :: scalingfactor
    !> integrated squared spectral function to get lifetime
    real(r8), dimension (:), allocatable :: tau

    complex(r8), dimension(:,:), allocatable :: dynamical_matrix
    complex(r8), dimension(:,:), allocatable :: phonon_eigenvector
    real(r8), dimension(:), allocatable :: phonon_frequency
contains
    procedure :: generate
    !procedure :: generate_interp
    procedure :: size_in_mem => se_size_in_mem
end type

type listofscatteringrates
    !> frequency at q''
    real(r8), dimension(:, :), allocatable :: omega3
    !> group velocity at q''
    real(r8), dimension(:, :, :), allocatable :: vel3
    !> three-phonon matrix elements, not squared (mode1,mode2,mode3,q)
    complex(r8), dimension(:, :, :, :), allocatable :: psi_3ph
    !> isotope matrix elements (mode1,mode2,q)
    real(r8), dimension(:, :, :), allocatable :: psi_iso
    !> make a note if q1 is gamma
    logical :: atgamma = .false.

    !> q-vectors are needed for evaluation of spectral functions
    real(r8), dimension(:, :), allocatable :: qvec3
    !> eigenvectors are needed for spectral functions
    complex(r8), dimension(:, :, :), allocatable :: egv3
    contains
    !> calculate matrix elements
    procedure :: generate=>generate_scatteringrates
end type

! Prefactors, to make sure they are the same all the time.
real(r8), parameter :: threephonon_prefactor = lo_pi/16.0_r8
real(r8), parameter :: fourphonon_prefactor = 1.0_r8/8.0_r8
real(r8), parameter :: isotope_prefactor = lo_pi/4.0_r8

interface ! scatteringrates
    module subroutine generate_scatteringrates(sr, qpoint, ompoint, gpoint, qp, dr, uc, fc, fct, isoscatter, threephononscatter, skipsym, eigenvectors, closedgrid, tmr, mw, mem, verbosity)
        class(listofscatteringrates), intent(out) :: sr
        type(lo_qpoint) :: qpoint
        type(lo_phonon_dispersions_qpoint), intent(in) :: ompoint
        type(lo_phonon_dispersions_qpoint), intent(in) :: gpoint
        class(lo_qpoint_mesh), intent(in) :: qp
        type(lo_phonon_dispersions), intent(in) :: dr
        type(lo_crystalstructure), intent(in) :: uc
        type(lo_forceconstant_secondorder), intent(inout) :: fc
        type(lo_forceconstant_thirdorder), intent(in) :: fct
        logical, intent(in) :: isoscatter, threephononscatter, skipsym, eigenvectors, closedgrid
        type(lo_timer), intent(inout) :: tmr
        type(lo_mpi_helper), intent(inout) :: mw
        type(lo_mem_helper), intent(inout) :: mem
        integer, intent(in) :: verbosity
    end subroutine
end interface

interface ! gaussian
    module subroutine isotope_imaginary_selfenergy_gaussian(wp, qp, dr, se, sr, mw, mem, verbosity)
        type(lo_phonon_dispersions_qpoint), intent(in) :: wp
        type(lo_phonon_gf), intent(inout) :: se
        class(lo_qpoint_mesh), intent(in) :: qp
        type(lo_phonon_dispersions), intent(in) :: dr
        type(listofscatteringrates), intent(in) :: sr
        type(lo_mpi_helper), intent(inout) :: mw
        type(lo_mem_helper), intent(inout) :: mem
        integer, intent(in) :: verbosity
    end subroutine
    module subroutine threephonon_imaginary_selfenergy_gaussian(wp, se, sr, qp, dr, temperature, mw, mem, verbosity)
        type(lo_phonon_dispersions_qpoint), intent(in) :: wp
        type(lo_phonon_gf), intent(inout) :: se
        type(listofscatteringrates), intent(inout) :: sr
        class(lo_qpoint_mesh), intent(in) :: qp
        type(lo_phonon_dispersions), intent(in) :: dr
        real(r8), intent(in) :: temperature
        type(lo_mpi_helper), intent(inout) :: mw
        type(lo_mem_helper), intent(inout) :: mem
        integer, intent(in) :: verbosity
    end subroutine
end interface

interface ! tetrahedron
    module subroutine isotope_imaginary_selfenergy_tetrahedron(wp, qp, dr, se, sr, mw, mem, verbosity)
        type(lo_phonon_dispersions_qpoint), intent(in) :: wp
        class(lo_qpoint_mesh), intent(in) :: qp
        type(lo_phonon_dispersions), intent(in) :: dr
        type(lo_phonon_gf), intent(inout) :: se
        type(listofscatteringrates), intent(in) :: sr
        type(lo_mpi_helper), intent(inout) :: mw
        type(lo_mem_helper), intent(inout) :: mem
        integer, intent(in) :: verbosity
    end subroutine
    module subroutine threephonon_imaginary_selfenergy_tetrahedron(wp, qp, sr, dr, temperature, se, mw, mem, verbosity)
        type(lo_phonon_dispersions_qpoint), intent(in) :: wp
        class(lo_qpoint_mesh), intent(in) :: qp
        type(lo_phonon_dispersions), intent(in) :: dr
        type(listofscatteringrates), intent(inout) :: sr
        type(lo_phonon_gf), intent(inout) :: se
        real(r8), intent(in) :: temperature
        type(lo_mpi_helper), intent(inout) :: mw
        type(lo_mem_helper), intent(inout) :: mem
        integer, intent(in) :: verbosity
    end subroutine
end interface

interface ! fourthorder
    module subroutine fourphonon_selfenergy(qpoint, wp, gp, qp, uc, temperature, dr, fcf, delta, skipsym, mw, mem, verbosity)
        type(lo_qpoint), intent(in) :: qpoint
        type(lo_phonon_dispersions_qpoint), intent(in) :: wp
        type(lo_phonon_dispersions_qpoint), intent(in) :: gp
        class(lo_qpoint_mesh), intent(in) :: qp
        type(lo_crystalstructure), intent(in) :: uc
        type(lo_phonon_dispersions), intent(in) :: dr
        type(lo_forceconstant_fourthorder), intent(in) :: fcf
        real(r8), intent(in) :: temperature
        real(r8), dimension(:), intent(out) :: delta
        logical, intent(in) :: skipsym
        type(lo_mpi_helper), intent(inout) :: mw
        type(lo_mem_helper), intent(inout) :: mem
        integer, intent(in) :: verbosity
    end subroutine
end interface

contains

!> Generate the self-energy at a single q-point
subroutine generate(se, qpoint, qdir, wp, uc, fc, fct, fcf, qp, dr, opts, tmr, mw, mem, verbosity)
    !> self energy
    class(lo_phonon_gf), intent(out) :: se
    !> qpoint of interest
    class(lo_qpoint), intent(in) :: qpoint
    !> direction of probe?
    real(r8), dimension(3), intent(in) :: qdir
    !> harmonic properties at this q-point
    type(lo_phonon_dispersions_qpoint), intent(in) :: wp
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
    !> harmonic properties on this mesh
    type(lo_phonon_dispersions), intent(in) :: dr
    !> all settings
    type(lo_opts), intent(in) :: opts
    !> timer (start and stop outside this routine)
    type(lo_timer), intent(inout) :: tmr
    !> MPI communicator
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem
    !> talk a lot
    integer, intent(in) :: verbosity

    ! scattering rates container
    type(listofscatteringrates) :: sr
    !> harmonic properties at Gamma
    type(lo_phonon_dispersions_qpoint) :: gp,nagp

    call mem%tick()
    call tmr%tick()

    ! First thing to do is to initialize all arrays, and set all options
    setopts: block
        real(r8), dimension(:,:), allocatable :: zmode
        real(r8), dimension(3,3) :: m0,m1
        real(r8), dimension(3,3) :: eps0,eps1,egv,iegv,sqrtm,isqrtm
        real(r8) :: f0
        complex(r8), dimension(3) :: cv0
        real(r8), dimension(3) :: v0,v1
        integer :: i,j,imode,iatom,ix,ialpha
        type(lo_photon_qpoint) :: photon

        se%integrationtype = opts%integrationtype      ! How to integrate
        se%n_energy = opts%nf                          ! Number of points on the energy axis
        se%n_mode = uc%na*3                            ! Number of modes
        se%smearing_prefactor = opts%sigma             ! Adjustment of default smearing parameter
        se%isotope_scattering = opts%isotopescattering ! include isotope scattering?
        se%thirdorder_scattering = opts%thirdorder     ! include threephonon term?
        se%fourthorder_scattering = opts%fourthorder   ! include fourphonon term?
        se%diagonal = opts%diagonal                    ! calculate only the diagonal part of the self-energy
        se%qdir = qdir                                 ! Make note on the probe direction
        se%skipsym = .false.                           ! Make sure we know exactly when to skip symmetry things
        if (opts%qpointpath) se%skipsym = .true.
        if (opts%grid) se%skipsym = .true.
        ! Make space for all the necessary arrays
        allocate (se%energy_axis(se%n_energy))
        allocate (se%im_3ph(se%n_energy, se%n_mode))
        allocate (se%im_iso(se%n_energy, se%n_mode))
        allocate (se%re_3ph(se%n_energy, se%n_mode))
        allocate (se%re_4ph(se%n_energy, se%n_mode))
        se%energy_axis=0.0_r8
        se%im_3ph=0.0_r8
        se%im_iso=0.0_r8
        se%re_3ph=0.0_r8
        se%re_4ph=0.0_r8

        ! Get the energy range
        call lo_linspace(0.0_r8, opts%maxf, se%energy_axis)

        ! Now things should be clean and nice. Maybe say what we are about to do?
        if (verbosity .gt. 1) then
            ! Get harmonic properties at Gamma with the proper direction for this q-point.
            call nagp%generate(fc, uc, mem, qvec=[0.0_r8, 0.0_r8, 0.0_r8], qdirection=[0.0_r8, 0.0_r8, 0.0_r8])

            ! Quick and dirty place to calculate mode activity
            allocate(zmode(3,se%n_mode))
            eps0=0.0_r8
            zmode=0.0_r8
            do imode=1,se%n_mode
                do iatom=1,uc%na
                    ! cv0=wp%egv( (iatom-1)*3+1:iatom*3,imode )
                    ! cv0=matmul(fc%loto%born_effective_charges(:,:,iatom),cv0)
                    ! if ( wp%omega(imode) .gt. lo_freqtol ) then
                    !     f0=uc%invsqrtmass(iatom)/sqrt(2.0_r8*wp%omega(imode))
                    ! else
                    !     f0=0.0_r8
                    ! endif

                    cv0=nagp%egv( (iatom-1)*3+1:iatom*3,imode )
                    cv0=matmul(fc%loto%born_effective_charges(:,:,iatom),cv0)
                    if ( nagp%omega(imode) .gt. lo_freqtol ) then
                        f0=uc%invsqrtmass(iatom)/sqrt(2.0_r8*nagp%omega(imode))
                    else
                        f0=0.0_r8
                    endif

                    zmode(:,imode)=zmode(:,imode) + f0*real(cv0,r8)
                enddo

                if ( nagp%omega(imode) .gt. lo_freqtol ) then
                    f0=2.0_r8/nagp%omega(imode)
                    f0=f0/uc%volume
                    f0=f0*4*lo_pi
                    eps0=eps0 + lo_outerproduct(zmode(:,imode),zmode(:,imode))*f0
                endif
            enddo

            write(*,*) 'raw analytical:'
            do i = 1, dr%n_mode
                if ( nagp%omega(i) .gt. lo_freqtol ) then
                    f0=2.0_r8/nagp%omega(i)
                    f0=f0/uc%volume
                    f0=f0*4*lo_pi
                    f0=sqrt(f0)
                else
                    f0=0.0_r8
                endif

                write(*,"(1X,I4,4(1X,F23.16))") i,nagp%omega(i),zmode(:,i)*f0 !,norm2(matmul(m0,zmode(:,i))),norm2(matmul(m1,zmode(:,i)))
            enddo
            do i=1,3
                write(*,*) fc%loto%eps(i,:)
            enddo

            call photon%generate(uc,fc,qvec=qdir,qdirection=qdir)
            egv=photon%egv(:,[3,2,1])
            call square_root_3x3matrix(fc%loto%eps,sqrtm,isqrtm)
            do i=1,3
                egv(:,i)=matmul(sqrtm,egv(:,i))
                egv(:,i)=egv(:,i)/norm2(egv(:,i))
            enddo
            m0=matmul(egv,transpose(egv))
            iegv=lo_invert3x3matrix(egv)

            write(*,*) 'Calculating phonon self-energy'
            write(*,*) '      isotope scattering: ', se%isotope_scattering
            write(*,*) '  third order scattering: ', se%thirdorder_scattering
            write(*,*) ' fourth order scattering: ', se%fourthorder_scattering
            write(*,*) '       baseline smearing: ', se%smearing_prefactor*lo_mean(dr%default_smearing)*lo_frequency_hartree_to_thz, ' Thz'
            write(*,*) '             temperature: ', tochar(opts%temperature), ' K'
            write(*,*) '    harmonic frequencies:'
            do i = 1, dr%n_mode
                write (*, *) '    mode ', tochar(i, -3), ', omega: ', tochar(wp%omega(i)*lo_frequency_Hartree_to_THz, 6), ' THz'
            end do
            write(*,*) '        optical activity:',qdir
            v0=qdir/norm2(qdir)
            m0=0.0_r8
            m1=0.0_r8
            do i=1,3
                do j=1,3
                    m0(i,j)=m0(i,j)+v0(i)*v0(j)
                    m1(i,j)=m1(i,j)-v0(i)*v0(j)
                enddo
                m1(i,i)=m1(i,i)+1.0_r8
            enddo
            do i = 1, dr%n_mode
                write(*,"(1X,I4,6(2X,F14.6))") i,nagp%omega(i)*lo_frequency_Hartree_to_THz,zmode(:,i),norm2(matmul(m0,zmode(:,i))),norm2(matmul(m1,zmode(:,i)))
            enddo

            write(*,*) 'eps:'
            do i=1,3
                write(*,*) lo_chop(eps0(:,i) + fc%loto%eps(:,i),1E-9_r8)
            enddo
            eps1=matmul(iegv,matmul(eps0 + fc%loto%eps,egv))
            !eps1=matmul(transpose(egv),matmul(eps0,egv))
            write(*,*) 'eps rotated:'
            do i=1,3
                write(*,*) lo_chop(eps1(:,i),1E-9_r8)
            enddo

            ! And again, with the non-analytical term
            zmode=0.0_r8
            eps0=0.0_r8
            do imode=1,se%n_mode
                do iatom=1,uc%na
                    cv0=wp%egv( (iatom-1)*3+1:iatom*3,imode )
                    cv0=matmul(fc%loto%born_effective_charges(:,:,iatom),cv0)
                    if ( wp%omega(imode) .gt. lo_freqtol ) then
                        f0=uc%invsqrtmass(iatom)/sqrt(2.0_r8*wp%omega(imode))
                    else
                        f0=0.0_r8
                    endif

                    zmode(:,imode)=zmode(:,imode) + f0*real(cv0,r8)
                enddo

                if ( nagp%omega(imode) .gt. lo_freqtol ) then
                    f0=2.0_r8/wp%omega(imode)
                    f0=f0/uc%volume
                    f0=f0*4*lo_pi
                    eps0=eps0 + lo_outerproduct(zmode(:,imode),zmode(:,imode))*f0
                endif

            enddo

            write(*,*) 'raw non-analytical:'
            do i = 1, dr%n_mode
                if ( wp%omega(i) .gt. lo_freqtol ) then
                    f0=2.0_r8/wp%omega(i)
                    f0=f0/uc%volume
                    f0=f0*4*lo_pi
                    f0=sqrt(f0)
                else
                    f0=0.0_r8
                endif

                write(*,"(1X,I4,4(1X,F23.16))") i,wp%omega(i),zmode(:,i)*f0 !,norm2(matmul(m0,zmode(:,i))),norm2(matmul(m1,zmode(:,i)))
            enddo
            do i=1,3
                write(*,*) fc%loto%eps(i,:)
            enddo


            write(*,*) '        optical activity:',qdir
            v0=qdir/norm2(qdir)
            m0=0.0_r8
            m1=0.0_r8
            do i=1,3
                do j=1,3
                    m0(i,j)=m0(i,j)+v0(i)*v0(j)
                    m1(i,j)=m1(i,j)-v0(i)*v0(j)
                enddo
                m1(i,i)=m1(i,i)+1.0_r8
            enddo
            do i = 1, dr%n_mode
                write(*,"(1X,I4,6(2X,F14.6))") i,wp%omega(i)*lo_frequency_Hartree_to_THz,zmode(:,i),norm2(matmul(m0,zmode(:,i))),norm2(matmul(m1,zmode(:,i)))
            enddo

            write(*,*) 'eps:'
            do i=1,3
                write(*,*) lo_chop(eps0(:,i) + fc%loto%eps(:,i),1E-9_r8)
            enddo
            ! Now rotate eps?
            !call lo_symmetric_eigensystem_3x3matrix(m1,v1,egv)


            !call square_root_3x3matrix(fc%loto%eps,sqrtm,isqrtm)
            !egv=matmul(isqrtm,photon%egv)*sqrt(uc%volume)


            ! write(*,*) 'm0:',v1
            ! do i=1,3
            !     write(*,*) egv(i,:)
            ! enddo
            ! write(*,*) 'm1:',photon%omega
            ! do i=1,3
            !     write(*,*) real(photon%egv(i,:),r8)
            ! enddo


            !eps1=matmul(egv,matmul(eps0 + fc%loto%eps,transpose(egv)))
            eps1=matmul(iegv,matmul(eps0 + fc%loto%eps,egv))
            !eps1=matmul(transpose(egv),matmul(eps0,egv))
            write(*,*) 'eps rotated:'
            do i=1,3
                write(*,*) lo_chop(eps1(:,i),1E-9_r8)
            enddo
        end if

! write(*,*) 'done here for now! ',__FILE__,__LINE__
! stop

        ! Get harmonic properties at Gamma with the proper direction for this q-point.
        call gp%generate(fc, uc, mem, qvec=[0.0_r8, 0.0_r8, 0.0_r8], qdirection=qdir)

        ! If a closed grid, get Gamma consistent with the grid.
        if (opts%grid) then
            do i = 1, qp%n_irr_point
                if (norm2(qp%ip(i)%r) .gt. lo_sqtol) cycle
                gp%omega = dr%iq(i)%omega
                gp%egv = dr%iq(i)%egv
                gp%vel = dr%iq(i)%vel
                exit
            end do
        end if

        ! And some space for auxiliary information
        allocate (se%xmid(se%n_mode))
        allocate (se%xlo(se%n_mode))
        allocate (se%xhi(se%n_mode))
        allocate (se%scalingfactor(se%n_mode))
        allocate (se%tau(se%n_mode))
        se%xmid = 0.0_r8
        se%xlo = 0.0_r8
        se%xhi = 0.0_r8
        se%scalingfactor = 0.0_r8
        se%tau = 0.0_r8

        ! Also make sure we store some harmonic quantities


    end block setopts

    ! Store some harmonic quantities just to be on the safe side
    harmonicthings: block
        allocate(se%dynamical_matrix(se%n_mode,se%n_mode))
        allocate(se%phonon_eigenvector(se%n_mode,se%n_mode))
        allocate(se%phonon_frequency(se%n_mode))
        se%dynamical_matrix=0.0_r8
        se%phonon_eigenvector=0.0_r8
        se%phonon_frequency=0.0_r8

        call fc%dynamicalmatrix(uc,qpoint,se%dynamical_matrix,mem,qdirection=qdir)
        se%phonon_eigenvector=wp%egv
        se%phonon_frequency=wp%omega
    end block harmonicthings

    call tmr%tock('self-energy initialization')

    ! Now calculate all the matrix elements
    if (se%integrationtype .eq. 4) then
        ! Keep the eigenvectors after
        call sr%generate(qpoint, wp, gp, qp, dr, uc, fc, fct, se%isotope_scattering, se%thirdorder_scattering, se%skipsym, .true., opts%grid, tmr, mw, mem, verbosity)
    else
        ! Do not keep eigenvectors
        call sr%generate(qpoint, wp, gp, qp, dr, uc, fc, fct, se%isotope_scattering, se%thirdorder_scattering, se%skipsym, .false., opts%grid, tmr, mw, mem, verbosity)
    end if

    ! Start to actually calculate stuff, isotope things first
    if (se%isotope_scattering) then
        select case (se%integrationtype)
        case (1:2)
            call isotope_imaginary_selfenergy_gaussian(wp, qp, dr, se, sr, mw, mem, verbosity)
        case (3)
            call isotope_imaginary_selfenergy_tetrahedron(wp, qp, dr, se, sr, mw, mem, verbosity)
        case (4:5)
            ! Nothing, taken care of with the other integrals
        case default
            call lo_stop_gracefully(['Unknown integration type'], lo_exitcode_param, __FILE__, __LINE__, mw%comm)
        end select
    end if

    call tmr%tock('isotope integrals')

    ! Then three-phonon things
    if (se%thirdorder_scattering) then
        select case (se%integrationtype)
        case (1:2)
            call threephonon_imaginary_selfenergy_gaussian(wp, se, sr, qp, dr, opts%temperature, mw, mem, verbosity)
        case (3)
            call threephonon_imaginary_selfenergy_tetrahedron(wp, qp, sr, dr, opts%temperature, se, mw, mem, verbosity)
        ! case (4)
        !     call convolution_imaginary_selfenergy(se, wp, qp, dr, sr, ise, isf, uc, opts%temperature, mw, mem, verbosity)
        ! case (5)
        !     call convolution_imaginary_selfenergy(se, wp, qp, dr, sr, ise, isf, uc, opts%temperature, mw, mem, verbosity)
        case default
            call lo_stop_gracefully(['Unknown integration type'], lo_exitcode_param, __FILE__, __LINE__, mw%comm)
        end select
    end if

    call tmr%tock('three-phonon integrals')

    ! Maybe fourthorder things
    if (se%fourthorder_scattering) then
        fourthorder: block
            real(r8), dimension(:), allocatable :: delta
            integer :: j

            allocate (delta(dr%n_mode))
            call fourphonon_selfenergy(qpoint, wp, gp, qp, uc, opts%temperature, dr, fcf, delta, se%skipsym, mw, mem, verbosity)
            do j = 1, se%n_mode
                se%re_4ph(:, j) = delta(j)
            end do
            deallocate (delta)
        end block fourthorder
    end if

    call tmr%tock('four-phonon self-energy')

    ! finalize to ensure that it's reasonable.
    sanity: block
        ! Make sure the selfenergy is zero where it's supposed to be. First
        ! make sure it's at least not negative.
        se%im_3ph = max(se%im_3ph, 0.0_r8)
        se%im_iso = max(se%im_iso, 0.0_r8)
        ! zero at zero
        se%im_3ph(1, :) = 0.0_r8
        se%im_iso(1, :) = 0.0_r8
        ! zero at the end
        se%im_3ph(se%n_energy, :) = 0.0_r8
        se%im_iso(se%n_energy, :) = 0.0_r8
    end block sanity

    ! Kramers-Kronig-transform the imaginary part to get the real.
    if (se%thirdorder_scattering) then
        kktransform: block
            real(r8) :: pref = 2.0_r8/lo_pi
            complex(r8), dimension(:), allocatable :: z0
            complex(r8) :: eta
            real(r8), dimension(:), allocatable :: x, xs, y0
            real(r8) :: xp, dlx
            integer :: imode, ie, ctr

            call mem%allocate(x, se%n_energy, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%allocate(xs, se%n_energy, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%allocate(z0, se%n_energy, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%allocate(y0, se%n_energy, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

            x = se%energy_axis                  ! copy of x-axis
            xs = x**2                           ! x^2, precalculated
            dlx = x(2) - x(1)                     ! prefactor for riemann integral
            eta = lo_imag*(x(2) - x(1))*1E-8_r8   ! small imaginary thing to avoid divergence

            ctr = 0
            se%re_3ph = 0.0_r8
            do imode = 1, se%n_mode
            do ie = 1, se%n_energy
                ctr = ctr + 1
                if (mod(ctr, mw%n) .ne. mw%r) cycle
                xp = x(ie)
                y0 = se%im_3ph(:, imode)*x
                ! To anyone reading this code:
                ! The correct way to compute the principal value would be
                ! z0 = (xp + eta)**2 - xs
                ! However, it doesn't matter for the Im -> Re transform because we
                ! don't really hit 0.
                z0 = xp**2 - xs + eta
                y0 = real(y0/z0, r8)
                y0(1) = y0(1)*0.5_r8
                y0(se%n_energy) = y0(se%n_energy)*0.5_r8
                se%re_3ph(ie, imode) = sum(y0)*dlx
            end do
            end do
            call mw%allreduce('sum', se%re_3ph)
            se%re_3ph = se%re_3ph*pref

            call mem%deallocate(x, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%deallocate(xs, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%deallocate(z0, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%deallocate(y0, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        end block kktransform
        call tmr%tock('Kramers-Kronig transformation')
    end if

    ! Normalize the spectral functions
    normalize: block
        real(r8), parameter :: integraltol = 1E-13_r8
        real(r8), dimension(:), allocatable :: yim, yre, ysf
        real(r8) :: f0, f1, f2
        integer :: imode

        call mem%allocate(yim, se%n_energy, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(yre, se%n_energy, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(ysf, se%n_energy, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        yim = 0.0_r8
        yre = 0.0_r8
        ysf = 0.0_r8

        se%scalingfactor = 0.0_r8
        se%xmid = 0.0_r8
        se%xlo = 0.0_r8
        se%xhi = 0.0_r8
        se%tau= 0.0_r8
        do imode = 1, dr%n_mode
            if (wp%omega(imode) .lt. lo_freqtol) cycle
            if (mod(imode, mw%n) .ne. mw%r) cycle

            ! Evaluate rough spectral function
            yim = se%im_3ph(:, imode) + se%im_iso(:, imode)
            yre = se%re_3ph(:, imode) + se%re_4ph(:, imode)
            call evaluate_spectral_function(se%energy_axis, yim, yre, wp%omega(imode), ysf)
            ! Find peaks in the spectral function
            call find_spectral_function_max_and_fwhm(wp%omega(imode), dr%omega_max, se%energy_axis, yim, yre, se%xmid(imode), se%xlo(imode), se%xhi(imode))
            ! Integrate every which way to get normalization.
            call integrate_spectral_function(se%energy_axis, wp%omega(imode), yim, yre, se%xmid(imode), se%xlo(imode), se%xhi(imode), &
                                             1.0_r8, opts%temperature, integraltol, f0, f1, f2)
            se%scalingfactor(imode) = 1.0_r8/f0
            se%tau(imode) = f1
        end do
        call mw%allreduce('sum', se%scalingfactor)
        call mw%allreduce('sum', se%xmid)
        call mw%allreduce('sum', se%xhi)
        call mw%allreduce('sum', se%xlo)
        call mw%allreduce('sum', se%tau)

        call mem%deallocate(yim, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%deallocate(yre, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%deallocate(ysf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    end block normalize
    call tmr%tock('spectral function normalization')

    ! Make sure I did not mess up with memory management.
    call mem%tock(__FILE__, __LINE__, mw%comm)
end subroutine

!> size in memory, in bytes
function se_size_in_mem(se) result(mem)
    !> atom
    class(lo_phonon_gf), intent(in) :: se
    !> size in memory, bytes
    integer(i8) :: mem

    mem = 0
    mem = mem + storage_size(se)

    if (allocated(se%energy_axis)) mem = mem + storage_size(se%energy_axis)*size(se%energy_axis)
    if (allocated(se%im_3ph)) mem = mem + storage_size(se%im_3ph)*size(se%im_3ph)
    if (allocated(se%im_iso)) mem = mem + storage_size(se%im_iso)*size(se%im_iso)
    if (allocated(se%re_3ph)) mem = mem + storage_size(se%re_3ph)*size(se%re_3ph)
    if (allocated(se%re_4ph)) mem = mem + storage_size(se%re_4ph)*size(se%re_4ph)
    if (allocated(se%xmid)) mem = mem + storage_size(se%xmid)*size(se%xmid)
    if (allocated(se%xlo)) mem = mem + storage_size(se%xlo)*size(se%xlo)
    if (allocated(se%xhi)) mem = mem + storage_size(se%xhi)*size(se%xhi)
    if (allocated(se%scalingfactor)) mem = mem + storage_size(se%scalingfactor)*size(se%scalingfactor)
    mem = mem/8
end function

subroutine square_root_3x3matrix(m,sqrtm,isqrtm)
    !> (symmetric) matrix
    real(r8), dimension(3,3), intent(in) :: m
    !> square root of matrix
    real(r8), dimension(3,3), intent(out) :: sqrtm
    !> inverse square root of matrix
    real(r8), dimension(3,3), intent(out) :: isqrtm

    real(r8), dimension(3,3) :: eigenvector,m0,m1,m2,I3
    real(r8), dimension(3) :: eigenvalue
    real(r8) :: f0
    integer :: i

    ! Eigendecompose matrix
    call lo_symmetric_eigensystem_3x3matrix(m,eigenvalue,eigenvector)

    m0=0.0_r8
    m1=0.0_r8
    m2=0.0_r8
    I3=0.0_r8
    do i=1,3
        m0(i,i)=1.0_r8/eigenvalue(i)
        m1(i,i)=sqrt(abs(eigenvalue(i)))
        m2(i,i)=1.0_r8/sqrt(abs(eigenvalue(i)))
        I3(i,i)=1.0_r8
    enddo

    ! First check that we actually could do this!
    !m0=matmul(m0,eigenvector)
    !m0=matmul(transpose(eigenvector),m0)

    m0=matmul(m0,transpose(eigenvector))
    m0=matmul(eigenvector,m0)


    f0=norm2(I3-matmul(m0,m))
    if ( f0 .gt. 1E-13_r8 ) then

        m0=0.0_r8
        do i=1,3
            m0(i,i)=1.0_r8/eigenvalue(i)
        enddo

        m0=matmul(m0,eigenvector)
        m0=matmul(transpose(eigenvector),m0)

        !m0=matmul(m0,transpose(eigenvector))
        !m0=matmul(eigenvector,m0)

        m0=matmul(m0,m)

        write(*,*) 'm',m(1,:)
        write(*,*) 'm',m(2,:)
        write(*,*) 'm',m(3,:)

        write(*,*) 'm0',m0(1,:)
        write(*,*) 'm0',m0(2,:)
        write(*,*) 'm0',m0(3,:)

        write(*,*) 'f0',f0
        write(*,*) 'egv',eigenvalue
        call lo_stop_gracefully(['Singular matrix'],lo_exitcode_param,__FILE__,__LINE__)
    endif

    ! square root
    ! m1=matmul(m1,eigenvector)
    ! sqrtm=matmul(transpose(eigenvector),m1)

    m1=matmul(m1,transpose(eigenvector))
    sqrtm=matmul(eigenvector,m1)

    ! inverse square root
    ! m2=matmul(m2,eigenvector)
    ! isqrtm=matmul(transpose(eigenvector),m2)
    m2=matmul(m2,transpose(eigenvector))
    isqrtm=matmul(eigenvector,m2)

    ! check that things makes sense!
    f0=norm2(matmul(sqrtm,isqrtm)-I3)
    if ( f0 .gt. 1E-13_r8 ) then
        call lo_stop_gracefully(['Singular matrix'],lo_exitcode_param,__FILE__,__LINE__)
    endif

    f0=norm2(matmul(matmul(isqrtm,m),isqrtm)-I3)
    if ( f0 .gt. 1E-13_r8 ) then
        call lo_stop_gracefully(['Singular matrix'],lo_exitcode_param,__FILE__,__LINE__)
    endif
end subroutine

end module
