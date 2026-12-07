module lo_polariton_dos
use konstanter, only: r8, i8, lo_iou, lo_sqtol, lo_twopi, lo_pi, lo_tol, lo_huge, lo_hugeint, lo_freqtol, lo_imag, lo_degenvector, lo_status, &
                      lo_frequency_Hartree_to_THz, lo_exitcode_symmetry, lo_exitcode_param, lo_kappa_au_to_SI, lo_kb_hartree, &
                      lo_A_to_bohr, lo_frequency_THz_to_Hartree,lo_frequency_Hartree_to_icm,lo_frequency_Hartree_to_meV
use gottochblandat, only: walltime, lo_progressbar_init, lo_progressbar, lo_lorentz, lo_trapezoid_integration, &
                          lo_linear_interpolation, lo_trueNtimes, lo_gauss, tochar, lo_planck, lo_linspace, &
                          lo_put_function_on_new_axis, lo_looptimer, lo_chop, lo_mean, lo_sqnorm, lo_outerproduct, &
                          lo_harmonic_oscillator_cv, open_file, lo_flattentensor, lo_unflatten_2tensor, &
                          lo_clean_fractional_coordinates, lo_points_on_sphere
use lo_sorting, only: lo_qsort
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
use lo_polariton_dispersion_relations, only: lo_polariton_dispersions,lo_polariton_qpoint,lo_photon_qpoint
use lo_phonon_bandstructure_on_path, only: lo_phonon_bandstructure
use type_phonon_dos, only: lo_phonon_dos
use hdf5_wrappers, only: lo_hdf5_helper
use fftw_wrappers, only: lo_convolution, lo_fft, lo_ifft, lo_abcd_convolution

use options, only: lo_opts
use polariton_selfenergy, only: lo_polariton_greensfunction
use lineshape_helper

! use scatteringrates, only: lo_listofscatteringrates
! use lo_realspace_selfenergy, only: lo_interpolated_selfenergy
! use lo_thermal_transport, only: lo_thermal_conductivity

use lineshape_helper, only: &
    evaluate_spectral_function, taperfn_im, &
    gaussian_smear_spectral_function, &
    lo_spectralfunction_helper, index_on_grid, &
    find_spectral_function_max_and_fwhm, &
    integrate_spectral_function, &
    lo_convolution_helper, &
    gaussian_smear_distribution, &
    ensure_degeneracy
use lo_quasiparticle_matrix_elements, only: &
    lo_quasiparticle_matrix_element_helper

! use type_blas_lapack_wrappers, only: lo_gemm

implicit none
private
public :: lo_calculate_polariton_dos
public :: lo_calculate_anharmonic_polariton_dos

!> polariton density of states
type lo_polariton_density_of_states
    !> number of frequency points
    integer :: n_dos=-lo_hugeint
    !> frequency axis
    real(r8), dimension(:), allocatable :: omega
    !> bare photon DOS
    real(r8), dimension(:), allocatable :: y_photon
    !> bare phonon DOS
    real(r8), dimension(:), allocatable :: y_phonon
    !> polariton DOS
    real(r8), dimension(:), allocatable :: y_polariton_photon
    real(r8), dimension(:), allocatable :: y_polariton_phonon
end type

!> simplest possible mesh around Gamma
type ps_small_qgrid_around_gamma
    integer :: n_qpoint=-lo_hugeint
    real(r8) :: weight=-lo_huge
    real(r8) :: radius=-lo_huge
    type(lo_qpoint), dimension(:), allocatable :: q

    ! Bare phonon frequency
    real(r8), dimension(:,:), allocatable :: phonon_omega
    real(r8), dimension(:,:), allocatable :: phonon_sigma
    ! Bare photon frequency
    real(r8), dimension(:,:), allocatable :: photon_omega
    real(r8), dimension(:,:), allocatable :: photon_sigma
    ! Polariton frequency
    real(r8), dimension(:,:), allocatable :: polariton_omega
    real(r8), dimension(:,:), allocatable :: polariton_sigma
    real(r8), dimension(:,:), allocatable :: polariton_weight
    ! Weighting factor
end type

contains

subroutine lo_calculate_anharmonic_polariton_dos(uc,fc,fct,fcf,di,qp,isf,dr,pdr,opts,tmr,mw,mem)
    !> crystal structure
    type(lo_crystalstructure), intent(inout) :: uc
    !> second order force constant
    type(lo_forceconstant_secondorder), intent(inout) :: fc
    !> third order force constant
    type(lo_forceconstant_thirdorder), intent(in) :: fct
    !> fourth order force constant
    type(lo_forceconstant_fourthorder), intent(in) :: fcf
    !> dielectric interactions
    type(lo_dielectric_tensor), intent(in) :: di
    !> q-point mesh
    class(lo_qpoint_mesh), allocatable, intent(in) :: qp
    !> tabulated and smeared spectral functions
    type(lo_spectralfunction_helper), intent(in) :: isf
    !> harmonic properties on this mesh
    type(lo_phonon_dispersions), intent(in) :: dr
    !> non-interacting polariton dispersions
    type(lo_polariton_dispersions), intent(in) :: pdr
    !> all settings
    type(lo_opts), intent(in) :: opts
    !> timer
    type(lo_timer), intent(inout) :: tmr
    !> mpi communicator
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem

    type(lo_polariton_greensfunction) :: gf
    type(ps_small_qgrid_around_gamma) :: tq
    type(lo_polariton_density_of_states) :: pd
    real(r8) :: baseline_smearing

    init: block
        integer, parameter :: n_dos=5000

        type(lo_photon_qpoint) :: photon
        type(lo_phonon_dispersions_qpoint) :: phonon
        type(lo_polariton_qpoint) :: polariton
        real(r8), dimension(:), allocatable :: dr0
        real(r8) :: f0

        integer :: i,j

        ! We are essentially doing a really tight q-grid around Gamma.
        ! I'm not sure what the simplest way of doing that is.
        ! My first guess would be that I create a perfectly normal q-grid,
        ! only shrunk to be really small.
        call lo_generate_tight_qmesh(tq,5,fc)

        ! Pre-calculate the q-independent self-energy
        call gf%init(uc,opts,opts%verbosity+1)
        call gf%qindependent_selfenergy(qp, pdr, uc, fc, fct, di, tmr, mw, mem, opts%verbosity)

        ! Get the bare dispersions on this grid?
        allocate(tq%phonon_omega(3*uc%na,tq%n_qpoint))
        allocate(tq%phonon_sigma(3*uc%na,tq%n_qpoint))
        allocate(tq%photon_omega(2,tq%n_qpoint))
        allocate(tq%photon_sigma(2,tq%n_qpoint))
        allocate(tq%polariton_omega(3*uc%na+2,tq%n_qpoint))
        allocate(tq%polariton_sigma(3*uc%na+2,tq%n_qpoint))
        allocate(tq%polariton_weight(3*uc%na+2,tq%n_qpoint))

        tq%phonon_omega=0.0_r8
        tq%phonon_sigma=0.0_r8
        tq%photon_omega=0.0_r8
        tq%photon_sigma=0.0_r8
        tq%polariton_omega=0.0_r8
        tq%polariton_sigma=0.0_r8
        tq%polariton_weight=0.0_r8

        do i=1,tq%n_qpoint
            if ( mod(i,mw%n) .ne. mw%r ) cycle

            if ( tq%n_qpoint .gt. 300 ) then
                if ( mod(i,300) .eq. 0 ) then
                write(*,*) 'round1 qpoint ',i,'out of',tq%n_qpoint
                endif
            endif

            call photon%generate(uc,fc,qpoint=tq%q(i))
            call phonon%generate(fc,uc,mem,qpoint=tq%q(i))
            call polariton%generate(phonon,photon,uc,fc,mem,qpoint=tq%q(i))

            tq%phonon_omega(:,i)=phonon%omega
            tq%photon_omega(:,i)=photon%omega
            tq%polariton_omega(:,i)=polariton%omega
            tq%polariton_weight(:,i)=polariton%projection
        enddo
        call mw%allreduce('sum',tq%phonon_omega)
        call mw%allreduce('sum',tq%photon_omega)
        call mw%allreduce('sum',tq%polariton_omega)
        call mw%allreduce('sum',tq%polariton_weight)

        ! Let's try to sort out some kind of smearing parameter?
        allocate(dr0(tq%n_qpoint))
        do i=1,tq%n_qpoint
            dr0(i)=tq%photon_omega(2,i)
        enddo
        call lo_qsort(dr0)
        f0=0.0_r8
        do i=1,tq%n_qpoint-1
            f0=max(f0,abs(dr0(i+1)-dr0(i)))
        enddo
        baseline_smearing=f0/2

        ! Try to get some adaptive smearing going
        do i=1,tq%n_qpoint
            if ( mod(i,mw%n) .ne. mw%r ) cycle

            if ( tq%n_qpoint .gt. 300 ) then
                if ( mod(i,300) .eq. 0 ) then
                write(*,*) 'round2 qpoint ',i,'out of',tq%n_qpoint
                endif
            endif

            call photon%generate(uc,fc,qpoint=tq%q(i))
            call phonon%generate(fc,uc,mem,qpoint=tq%q(i))
            call polariton%generate(phonon,photon,uc,fc,mem,qpoint=tq%q(i))

            do j=1,2
                tq%photon_sigma(j,i)=adaptive_sigma(tq%radius,photon%vel(:,j),baseline_smearing,opts%sigma)
            enddo
            do j=1,uc%na*3
                tq%phonon_sigma(j,i)=adaptive_sigma(tq%radius,phonon%vel(:,j),baseline_smearing,opts%sigma)
            enddo
            do j=1,uc%na*3+2
                tq%polariton_sigma(j,i)=adaptive_sigma(tq%radius,polariton%vel(:,j),baseline_smearing,opts%sigma)
            enddo
        enddo
        call mw%allreduce('sum',tq%phonon_sigma)
        call mw%allreduce('sum',tq%photon_sigma)
        call mw%allreduce('sum',tq%polariton_sigma)

        tq%phonon_sigma=baseline_smearing
        !tq%polariton_sigma=baseline_smearing
        tq%photon_sigma=baseline_smearing

        ! And space for the actual DOS
        pd%n_dos=n_dos
        allocate(pd%omega(pd%n_dos))
        allocate(pd%y_phonon(pd%n_dos))
        allocate(pd%y_photon(pd%n_dos))
        allocate(pd%y_polariton_photon(pd%n_dos))
        allocate(pd%y_polariton_phonon(pd%n_dos))
        pd%omega=0.0_r8
        pd%y_phonon=0.0_r8
        pd%y_photon=0.0_r8
        pd%y_polariton_photon=0.0_r8
        pd%y_polariton_phonon=0.0_r8
        f0=maxval(tq%photon_omega)
        call lo_linspace(0.0_r8,f0,pd%omega)
    end block init

    integrate: block
        type(lo_photon_qpoint) :: photon
        type(lo_phonon_dispersions_qpoint) :: phonon
        type(lo_polariton_qpoint) :: polariton
        real(r8), dimension(:), allocatable :: bufi,bufr,bufs
        real(r8) :: f0,invf,sigma,omega
        integer :: i,j,k,l
        integer :: ilo,ihi,ie
        ! First we get the bare photon part?

        invf=pd%n_dos/maxval(pd%omega)

        pd%y_phonon=0.0_r8
        pd%y_photon=0.0_r8
        pd%y_polariton_photon=0.0_r8
        pd%y_polariton_phonon=0.0_r8

        allocate(bufi(pd%n_dos))
        allocate(bufr(pd%n_dos))
        allocate(bufs(pd%n_dos))

        do i=1,tq%n_qpoint
            !if ( mod(i,mw%n) .ne. mw%r ) cycle

            !if ( tq%n_qpoint .gt. 300 ) then
                if ( mw%talk ) then
                    write(*,*) 'round3 qpoint ',i,'out of',tq%n_qpoint
                endif
            !endif


            ! Now we get the actual self-energy at this point. Brutal.
            call photon%generate(uc,fc,qpoint=tq%q(i))
            call phonon%generate(fc,uc,mem,qpoint=tq%q(i))
            call polariton%generate(phonon,photon,uc,fc,mem,qpoint=tq%q(i))
            call gf%generate(tq%q(i), polariton, &
                uc, fc, fct, fcf, qp, dr, pdr, &
                tmr, mw, mem, -1)
            ! Get the lineshape


            ! Get the photon part?
            do j=1,2
                omega=tq%photon_omega(j,i)
                if ( omega .lt. lo_freqtol ) cycle
                sigma=tq%photon_sigma(j,i)

                ilo=(omega-4*sigma)*invf
                ilo=max(ilo,1)
                ihi=(omega+4*sigma)*invf
                ihi=min(ihi,pd%n_dos)
                do ie=ilo,ihi
                    f0=lo_gauss(pd%omega(ie),omega,sigma)
                    pd%y_photon(ie)=pd%y_photon(ie)+f0*tq%weight
                enddo
            enddo

            ! Phonon part?
            do j=1,uc%na*3
                omega=tq%phonon_omega(j,i)
                if ( omega .lt. lo_freqtol ) cycle
                sigma=tq%phonon_sigma(j,i)
                !sigma=sigma*10
                ilo=(omega-4*sigma)*invf
                ilo=max(ilo,1)
                ihi=(omega+4*sigma)*invf
                ihi=min(ihi,pd%n_dos)
                do ie=ilo,ihi
                    f0=lo_gauss(pd%omega(ie),omega,sigma)
                    pd%y_phonon(ie)=pd%y_phonon(ie)+f0*tq%weight
                enddo
            enddo

            ! Polariton part
            do j=1,uc%na*3+2
                omega=tq%polariton_omega(j,i)
                if ( omega .lt. lo_freqtol ) cycle
                sigma=tq%polariton_sigma(j,i)

                ! First we evaluate the spectral function
                bufi=gf%im_3ph(:,j)+gf%im_iso(:,j)
                bufr=gf%re_3ph(:,j)+gf%re_4ph(:,j)
                do ie=1,pd%n_dos
                    bufs(ie)=interpolated_spectral_function(gf%energy_axis,bufi,bufr,polariton%omega(j),1.0_r8,pd%omega(ie))
                enddo
                !call evaluate_spectral_function(pd%omega, bufi, bufr, polariton%omega(j), bufs)
                ! Smear the spectral function, why not
                call gaussian_smear_spectral_function(pd%omega,sigma,bufs)

                pd%y_polariton_phonon=pd%y_polariton_phonon+bufs*tq%weight*tq%polariton_weight(j,i)
                pd%y_polariton_photon=pd%y_polariton_photon+bufs*tq%weight*(1.0_r8-tq%polariton_weight(j,i))

                ! ilo=(omega-4*sigma)*invf
                ! ilo=max(ilo,1)
                ! ihi=(omega+4*sigma)*invf
                ! ihi=min(ihi,pd%n_dos)
                ! do ie=ilo,ihi
                !     f0=lo_gauss(pd%omega(ie),omega,sigma)
                !     pd%y_polariton_phonon(ie)=pd%y_polariton_phonon(ie)+f0*tq%weight*tq%polariton_weight(j,i)
                !     pd%y_polariton_photon(ie)=pd%y_polariton_photon(ie)+f0*tq%weight*(1.0_r8-tq%polariton_weight(j,i))
                ! enddo
            enddo
        enddo

        ! call mw%allreduce('sum',pd%y_photon)
        ! call mw%allreduce('sum',pd%y_phonon)
        ! call mw%allreduce('sum',pd%y_polariton_phonon)
        ! call mw%allreduce('sum',pd%y_polariton_photon)
    end block integrate

    fixparabolic: block
        real(r8) :: gpref,xlo,xhi,f0,y0
        integer :: ilo,ihi,l,i
        ! We'll fit the free photon part to a parabola.
        ! It is quite simple since the Vandermonde matrix
        ! is just a vector. So it just becomes the average of dos/frequency squared.
        gpref=0.0_r8

        do i=1,pd%n_dos
            if ( pd%omega(i) .gt. 5.0_r8*dr%omega_max ) then
                ihi=i
                exit
            endif
        enddo

        do i=1,pd%n_dos
            if ( pd%omega(i) .gt. dr%omega_max*0.5_r8 ) then
                ilo=i
                exit
            endif
        enddo

        l=0
        do i=ilo,ihi
            gpref=gpref + pd%y_photon(i)/pd%omega(i)**2
            l=l+1
        enddo
        gpref=gpref/real(l,r8)

        ! Smoothly transition the photon DOS to a clean parabola.
        do i=1,pd%n_dos
            if ( pd%omega(i) .gt. 5.0_r8*dr%omega_max ) then
                ihi=i
                exit
            endif
        enddo

        do i=1,pd%n_dos
            if ( pd%omega(i) .gt. dr%omega_max*3.5_r8 ) then
                ilo=i
                exit
            endif
        enddo

        xlo=pd%omega(ilo)
        xhi=pd%omega(ihi)

        do i=1,pd%n_dos
            y0=gpref*pd%omega(i)**2
            if ( i .le. ilo ) cycle
            if ( i .lt. ihi ) then
                ! Smoothly join to parabola
                f0 = (pd%omega(i)-xlo)/(xhi-xlo)
                f0 = f0 * lo_pi
                f0 = (cos(f0)+1.0_r8)*0.5_r8
                pd%y_photon(i)=f0*pd%y_photon(i) + (1.0_r8-f0)*y0
                pd%y_polariton_phonon(i)=f0*pd%y_polariton_phonon(i) + (1.0_r8-f0)*y0
            else
                pd%y_photon(i)=y0
                pd%y_polariton_phonon(i)=y0
            endif
        enddo
    end block fixparabolic

    ! Then we dump it to file?
    if ( mw%talk ) then
        call write_polariton_dos_to_hdf5(pd,'outfile.anharmonic_polariton_dos.hdf5',opts%enhet)
    endif
end subroutine

subroutine lo_calculate_polariton_dos(uc,fc,fct,fcf,di,qp,isf,dr,pdr,opts,tmr,mw,mem)
    !> crystal structure
    type(lo_crystalstructure), intent(inout) :: uc
    !> second order force constant
    type(lo_forceconstant_secondorder), intent(inout) :: fc
    !> third order force constant
    type(lo_forceconstant_thirdorder), intent(in) :: fct
    !> fourth order force constant
    type(lo_forceconstant_fourthorder), intent(in) :: fcf
    !> dielectric interactions
    type(lo_dielectric_tensor), intent(in) :: di
    !> q-point mesh
    class(lo_qpoint_mesh), allocatable, intent(in) :: qp
    !> tabulated and smeared spectral functions
    type(lo_spectralfunction_helper), intent(in) :: isf
    !> harmonic properties on this mesh
    type(lo_phonon_dispersions), intent(in) :: dr
    !> non-interacting polariton dispersions
    type(lo_polariton_dispersions), intent(in) :: pdr
    !> all settings
    type(lo_opts), intent(in) :: opts
    !> timer
    type(lo_timer), intent(inout) :: tmr
    !> mpi communicator
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem

    type(ps_small_qgrid_around_gamma) :: tq
    type(lo_polariton_density_of_states) :: pd
    real(r8) :: baseline_smearing

    init: block
        integer, parameter :: n_dos=5000

        type(lo_photon_qpoint) :: photon
        type(lo_phonon_dispersions_qpoint) :: phonon
        type(lo_polariton_qpoint) :: polariton
        real(r8), dimension(:), allocatable :: dr0
        real(r8) :: f0

        integer :: i,j

        ! We are essentially doing a really tight q-grid around Gamma.
        ! I'm not sure what the simplest way of doing that is.
        ! My first guess would be that I create a perfectly normal q-grid,
        ! only shrunk to be really small.
        call lo_generate_tight_qmesh(tq,55,fc)

        ! Get the bare dispersions on this grid?
        allocate(tq%phonon_omega(3*uc%na,tq%n_qpoint))
        allocate(tq%phonon_sigma(3*uc%na,tq%n_qpoint))
        allocate(tq%photon_omega(2,tq%n_qpoint))
        allocate(tq%photon_sigma(2,tq%n_qpoint))
        allocate(tq%polariton_omega(3*uc%na+2,tq%n_qpoint))
        allocate(tq%polariton_sigma(3*uc%na+2,tq%n_qpoint))
        allocate(tq%polariton_weight(3*uc%na+2,tq%n_qpoint))

        tq%phonon_omega=0.0_r8
        tq%phonon_sigma=0.0_r8
        tq%photon_omega=0.0_r8
        tq%photon_sigma=0.0_r8
        tq%polariton_omega=0.0_r8
        tq%polariton_sigma=0.0_r8
        tq%polariton_weight=0.0_r8

        do i=1,tq%n_qpoint
            if ( mod(i,mw%n) .ne. mw%r ) cycle

            if ( tq%n_qpoint .gt. 300 ) then
                if ( mod(i,300) .eq. 0 ) then
                write(*,*) 'qpoint ',i,'out of',tq%n_qpoint
                endif
            endif

            call photon%generate(uc,fc,qpoint=tq%q(i))
            call phonon%generate(fc,uc,mem,qpoint=tq%q(i))
            call polariton%generate(phonon,photon,uc,fc,mem,qpoint=tq%q(i))

            tq%phonon_omega(:,i)=phonon%omega
            tq%photon_omega(:,i)=photon%omega
            tq%polariton_omega(:,i)=polariton%omega
            tq%polariton_weight(:,i)=polariton%projection
        enddo
        call mw%allreduce('sum',tq%phonon_omega)
        call mw%allreduce('sum',tq%photon_omega)
        call mw%allreduce('sum',tq%polariton_omega)
        call mw%allreduce('sum',tq%polariton_weight)

        ! Let's try to sort out some kind of smearing parameter?
        allocate(dr0(tq%n_qpoint))
        do i=1,tq%n_qpoint
            dr0(i)=tq%photon_omega(2,i)
        enddo
        call lo_qsort(dr0)
        f0=0.0_r8
        do i=1,tq%n_qpoint-1
            f0=max(f0,abs(dr0(i+1)-dr0(i)))
        enddo
        baseline_smearing=f0/2

        ! Try to get some adaptive smearing going
        do i=1,tq%n_qpoint
            if ( mod(i,mw%n) .ne. mw%r ) cycle

            if ( tq%n_qpoint .gt. 300 ) then
                if ( mod(i,300) .eq. 0 ) then
                write(*,*) 'qpoint ',i,'out of',tq%n_qpoint
                endif
            endif

            call photon%generate(uc,fc,qpoint=tq%q(i))
            call phonon%generate(fc,uc,mem,qpoint=tq%q(i))
            call polariton%generate(phonon,photon,uc,fc,mem,qpoint=tq%q(i))

            do j=1,2
                tq%photon_sigma(j,i)=adaptive_sigma(tq%radius,photon%vel(:,j),baseline_smearing,opts%sigma)
            enddo
            do j=1,uc%na*3
                tq%phonon_sigma(j,i)=adaptive_sigma(tq%radius,phonon%vel(:,j),baseline_smearing,opts%sigma)
            enddo
            do j=1,uc%na*3+2
                tq%polariton_sigma(j,i)=adaptive_sigma(tq%radius,polariton%vel(:,j),baseline_smearing,opts%sigma)
            enddo
        enddo
        call mw%allreduce('sum',tq%phonon_sigma)
        call mw%allreduce('sum',tq%photon_sigma)
        call mw%allreduce('sum',tq%polariton_sigma)

        tq%phonon_sigma=baseline_smearing
        !tq%polariton_sigma=baseline_smearing
        tq%photon_sigma=baseline_smearing

        ! And space for the actual DOS
        pd%n_dos=n_dos
        allocate(pd%omega(pd%n_dos))
        allocate(pd%y_phonon(pd%n_dos))
        allocate(pd%y_photon(pd%n_dos))
        allocate(pd%y_polariton_photon(pd%n_dos))
        allocate(pd%y_polariton_phonon(pd%n_dos))
        pd%omega=0.0_r8
        pd%y_phonon=0.0_r8
        pd%y_photon=0.0_r8
        pd%y_polariton_photon=0.0_r8
        pd%y_polariton_phonon=0.0_r8
        f0=maxval(tq%photon_omega)
        call lo_linspace(0.0_r8,f0,pd%omega)

    end block init

    integrate: block
        real(r8) :: f0,invf,sigma,omega
        integer :: i,j,k,l
        integer :: ilo,ihi,ie
        ! First we get the bare photon part?

        invf=pd%n_dos/maxval(pd%omega)

        pd%y_phonon=0.0_r8
        pd%y_photon=0.0_r8
        pd%y_polariton_photon=0.0_r8
        pd%y_polariton_phonon=0.0_r8

        do i=1,tq%n_qpoint
            if ( mod(i,mw%n) .ne. mw%r ) cycle

            if ( tq%n_qpoint .gt. 300 ) then
                if ( mod(i,300) .eq. 0 ) then
                write(*,*) 'qpoint ',i,'out of',tq%n_qpoint
                endif
            endif
            ! Get the photon part?
            do j=1,2
                omega=tq%photon_omega(j,i)
                if ( omega .lt. lo_freqtol ) cycle
                sigma=tq%photon_sigma(j,i)

                ilo=(omega-4*sigma)*invf
                ilo=max(ilo,1)
                ihi=(omega+4*sigma)*invf
                ihi=min(ihi,pd%n_dos)
                do ie=ilo,ihi
                    f0=lo_gauss(pd%omega(ie),omega,sigma)
                    pd%y_photon(ie)=pd%y_photon(ie)+f0*tq%weight
                enddo
            enddo

            ! Phonon part?
            do j=1,uc%na*3
                omega=tq%phonon_omega(j,i)
                if ( omega .lt. lo_freqtol ) cycle
                sigma=tq%phonon_sigma(j,i)
                !sigma=sigma*10
                ilo=(omega-4*sigma)*invf
                ilo=max(ilo,1)
                ihi=(omega+4*sigma)*invf
                ihi=min(ihi,pd%n_dos)
                do ie=ilo,ihi
                    f0=lo_gauss(pd%omega(ie),omega,sigma)
                    pd%y_phonon(ie)=pd%y_phonon(ie)+f0*tq%weight
                enddo
            enddo

            ! Polariton part
            do j=1,uc%na*3+2
                omega=tq%polariton_omega(j,i)
                if ( omega .lt. lo_freqtol ) cycle
                sigma=tq%polariton_sigma(j,i)

                ilo=(omega-4*sigma)*invf
                ilo=max(ilo,1)
                ihi=(omega+4*sigma)*invf
                ihi=min(ihi,pd%n_dos)
                do ie=ilo,ihi
                    f0=lo_gauss(pd%omega(ie),omega,sigma)
                    pd%y_polariton_phonon(ie)=pd%y_polariton_phonon(ie)+f0*tq%weight*tq%polariton_weight(j,i)
                    pd%y_polariton_photon(ie)=pd%y_polariton_photon(ie)+f0*tq%weight*(1.0_r8-tq%polariton_weight(j,i))
                enddo
            enddo
        enddo

        call mw%allreduce('sum',pd%y_photon)
        call mw%allreduce('sum',pd%y_phonon)
        call mw%allreduce('sum',pd%y_polariton_phonon)
        call mw%allreduce('sum',pd%y_polariton_photon)
    end block integrate

    fixparabolic: block
        real(r8) :: gpref,xlo,xhi,f0,y0
        integer :: ilo,ihi,l,i
        ! We'll fit the free photon part to a parabola.
        ! It is quite simple since the Vandermonde matrix
        ! is just a vector. So it just becomes the average of dos/frequency squared.
        gpref=0.0_r8

        do i=1,pd%n_dos
            if ( pd%omega(i) .gt. 5.0_r8*dr%omega_max ) then
                ihi=i
                exit
            endif
        enddo

        do i=1,pd%n_dos
            if ( pd%omega(i) .gt. dr%omega_max*0.5_r8 ) then
                ilo=i
                exit
            endif
        enddo

        l=0
        do i=ilo,ihi
            gpref=gpref + pd%y_photon(i)/pd%omega(i)**2
            l=l+1
        enddo
        gpref=gpref/real(l,r8)

        ! Smoothly transition the photon DOS to a clean parabola.
        do i=1,pd%n_dos
            if ( pd%omega(i) .gt. 5.0_r8*dr%omega_max ) then
                ihi=i
                exit
            endif
        enddo

        do i=1,pd%n_dos
            if ( pd%omega(i) .gt. dr%omega_max*3.5_r8 ) then
                ilo=i
                exit
            endif
        enddo

        xlo=pd%omega(ilo)
        xhi=pd%omega(ihi)

        do i=1,pd%n_dos
            y0=gpref*pd%omega(i)**2
            if ( i .le. ilo ) cycle
            if ( i .lt. ihi ) then
                ! Smoothly join to parabola
                f0 = (pd%omega(i)-xlo)/(xhi-xlo)
                f0 = f0 * lo_pi
                f0 = (cos(f0)+1.0_r8)*0.5_r8
                pd%y_photon(i)=f0*pd%y_photon(i) + (1.0_r8-f0)*y0
                pd%y_polariton_phonon(i)=f0*pd%y_polariton_phonon(i) + (1.0_r8-f0)*y0
            else
                pd%y_photon(i)=y0
                pd%y_polariton_phonon(i)=y0
            endif
        enddo

        ! Now we can make the phonon DOS a bit longer!
    end block fixparabolic

    ! Then we dump it to file?
    if ( mw%talk ) then
        call write_polariton_dos_to_hdf5(pd,'outfile.polariton_dos.hdf5',opts%enhet)
    endif
end subroutine

subroutine write_polariton_dos_to_hdf5(pd,filename,enhet)
    type(lo_polariton_density_of_states), intent(in) :: pd
    character(len=*), intent(in) :: filename
    character(len=3), intent(in) :: enhet

    type(lo_hdf5_helper) :: h5
    real(r8) :: unitfactor
    character(len=100) :: omstr,dosstr

    select case(enhet)
    case('thz')
        unitfactor=lo_frequency_hartree_to_THz
        omstr='THz'
        dosstr='States/THz'
    case('mev')
        unitfactor=lo_frequency_hartree_to_meV
        omstr='meV'
        dosstr='States/meV'
    case('icm')
        unitfactor=lo_frequency_hartree_to_icm
        omstr='cm^-1'
        dosstr='States/cm^-1'
    case default
        call lo_stop_gracefully(['Unknown unit'],lo_exitcode_param,__FILE__,__LINE__)
    end select

    call h5%init(__FILE__,__LINE__)
    call h5%open_file('write',trim(filename))

    call h5%store_data(pd%omega*unitfactor    ,h5%file_id,'frequencies',enhet=trim(omstr),dimensions='frequency')
    call h5%store_data(pd%y_photon/unitfactor, h5%file_id, 'bare_photon_dos')
    call h5%store_data(pd%y_phonon/unitfactor, h5%file_id, 'bare_phonon_dos')
    call h5%store_data(pd%y_polariton_phonon/unitfactor, h5%file_id, 'polariton_phonon')
    call h5%store_data(pd%y_polariton_photon/unitfactor, h5%file_id, 'polariton_photon')

    call h5%close_file()
    call h5%destroy(__FILE__,__LINE__)


end subroutine

!> create a tight q-mesh around the zone center in the simplest way possible?
subroutine lo_generate_tight_qmesh(tq,n,fc)
    !> tight q-mesh
    type(ps_small_qgrid_around_gamma), intent(out) :: tq
    !> grid dimensions?
    integer, intent(in) :: n
    !> second order force constant
    type(lo_forceconstant_secondorder), intent(inout) :: fc

    real(r8) :: q_max,spacing,f0
    integer :: i,j,k,l,ii,nrep

    if ( fc%loto%polariton_qmax .gt. 0.0_r8 ) then
        q_max = fc%loto%polariton_qmax*1.5_r8
    else
        call lo_stop_gracefully(['Need to set polariton scale'],lo_exitcode_param,__FILE__,__LINE__)
    endif

    ! Figure out a spacing?
    spacing=(q_max)/real(n,r8)

    ! Count points in sphere
    nrep = ceiling(n*0.5_r8)+1
    l=0
    do i=-nrep,nrep
    do j=-nrep,nrep
    do k=-nrep,nrep
        ii=i*i + j*j + k*k
        if ( ii .le. n*n ) l=l+1
    enddo
    enddo
    enddo

    ! Store q-points
    tq%n_qpoint=l
    allocate(tq%q(tq%n_qpoint))
    l=0
    f0=0.0_r8
    do i=-nrep,nrep
    do j=-nrep,nrep
    do k=-nrep,nrep
        ii=i*i + j*j + k*k
        if ( ii .le. n*n ) then
            l=l+1
            tq%q(l)%r = [i,j,k]*spacing
            tq%q(l)%n_invariant_operation = 0
            f0=max(f0,norm2(tq%q(l)%r))
        endif
    enddo
    enddo
    enddo
    ! And the weight
    tq%weight=spacing**3
    ! And adaptive radius
    tq%radius = (tq%weight*3.0_r8/4.0_r8/lo_pi)**(1.0_r8/3.0_r8)
    tq%radius = tq%radius/10
end subroutine

function adaptive_sigma(radius,gradient,default_sigma,scale) result(sigma)
    !> radius of this q-point that give appropriate volume
    real(r8), intent(in) :: radius
    !> gradient at this point
    real(r8), dimension(3), intent(in) :: gradient
    !> baseline sensible smearing
    real(r8), intent(in) :: default_sigma
    !> scaling factor
    real(r8), intent(in) :: scale
    !> resulting smearing parameter
    real(r8) :: sigma

    real(r8), parameter :: largefactor=10.0_r8              ! largest multiple of baseline
    real(r8), parameter :: smallfactor=1.0_r8/10.0_r8       ! smallest multiple of baseline
    real(r8), parameter :: prefactor=lo_twopi/sqrt(2.0_r8) ! prefactor that takes care of 2pi and stuff.

    sigma=scale*prefactor*radius*norm2(gradient)
    sigma=max(default_sigma*smallfactor*scale,sigma)
    sigma=min(default_sigma*largefactor*scale,sigma)
end function

end module
