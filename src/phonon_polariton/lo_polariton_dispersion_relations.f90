module lo_polariton_dispersion_relations
!!
use konstanter, only: i8, r8, lo_huge, lo_hugeint, lo_iou, lo_freqtol, lo_tiny, lo_exitcode_symmetry, lo_imag, lo_twopi, lo_frequency_Hartree_to_THz, &
                      lo_pi, lo_frequency_hartree_to_Hz, lo_sqtol, lo_exitcode_param, lo_frequency_Hartree_to_meV,&
                      lo_c_ms, lo_time_s_to_au, lo_A_to_bohr, lo_degenvector, lo_eps0, lo_mu0
use gottochblandat, only: tochar, walltime, lo_chop, lo_sqnorm, lo_complex_hermitian_eigenvalues_eigenvectors,&
    lo_points_on_sphere,lo_invert3x3matrix,lo_complex_gram_schmidt,lo_negsqrt,lo_trueNtimes,lo_progressbar,&
    lo_progressbar_init,lo_complex_gram_schmidt,lo_symmetric_eigensystem_3x3matrix
use mpi_wrappers, only: lo_mpi_helper, lo_stop_gracefully
use lo_memtracker, only: lo_mem_helper
use lo_timetracker, only: lo_timer
use type_crystalstructure, only: lo_crystalstructure
use type_forceconstant_secondorder, only: lo_forceconstant_secondorder
use type_forceconstant_thirdorder, only: lo_forceconstant_thirdorder
use type_blas_lapack_wrappers, only: lo_dsygvd,lo_zhegv,lo_gemm,lo_dgels,lo_gemv,lo_zheev
use type_qpointmesh, only: lo_qpoint, lo_get_small_group_of_qpoint
use type_phonon_dispersions, only: lo_phonon_dispersions_qpoint
use type_qpointmesh, only: lo_qpoint, lo_qpoint_mesh, lo_monkhorst_pack_mesh, lo_wedge_mesh, lo_fft_mesh, &
                           lo_get_small_group_of_qpoint
use hdf5_wrappers, only: lo_hdf5_helper
use lo_sorting, only: lo_qsort
use lo_brents_method, only: lo_brent_helper
use type_symmetryoperation, only: lo_eigenvector_transformation_matrix, lo_operate_on_vector, lo_expandoperation_pair
implicit none

private

public :: lo_photon_qpoint
public :: lo_polariton_qpoint
public :: lo_set_polariton_scale
public :: lo_polariton_dispersions

type lo_photon_qpoint
    !> polariton energy
    real(r8), dimension(2) :: omega=-lo_huge
    !> eigenvector
    real(r8), dimension(3,3) :: egv=-lo_huge
    !> group velocity
    real(r8), dimension(3,3) :: vel=-lo_huge
    contains
        procedure :: generate=>photon_eigenproblem
end type

type lo_polariton_qpoint
    !> polariton energy
    real(r8), dimension(:), allocatable :: omega
    !> U-vectors
    complex(r8), dimension(:,:), allocatable :: U
    !> inverse U-vectors
    complex(r8), dimension(:,:), allocatable :: iU
    !> theta-vectors
    complex(r8), dimension(:,:), allocatable :: theta
    !> V-vectors
    complex(r8), dimension(:,:), allocatable :: V
    !> inverse V-vectors
    complex(r8), dimension(:,:), allocatable :: iV
    !> group velocity!
    real(r8), dimension(:,:), allocatable :: vel
    !> project onto phonon/photon
    real(r8), dimension(:), allocatable :: projection
    contains
        procedure :: generate=>polariton_eigenproblem_v1
        procedure :: pack_to_buf=>pack_polariton_qpoint
        procedure :: unpack_from_buf=>unpack_polariton_qpoint
        procedure :: size_packed=>polariton_qpoint_size_packed
        procedure :: size_in_mem=>polariton_qpoint_size_in_mem
end type

!> Polariton dispersion relations in the full BZ
type lo_polariton_dispersions
    !> number of modes
    integer :: n_mode=-lo_hugeint
    !> points in the irreducible part
    type(lo_polariton_qpoint), dimension(:), allocatable :: iq
    !> points in the full zone
    type(lo_polariton_qpoint), dimension(:), allocatable :: aq
    !> largest frequency
    real(r8) :: omega_max = -lo_huge
    !> smallest nonzero frequency
    real(r8) :: omega_min = -lo_huge
    !> sensible default smearing, per mode
    real(r8), dimension(:), allocatable :: default_smearing
    contains
        procedure :: generate=>generate_dispersions
        procedure :: size_in_mem=>polariton_dispersions_size_in_mem
end type

interface
    module subroutine generate_dispersions(dr,qp,fc,p,mw,mem,verbosity)
        class(lo_polariton_dispersions), intent(out) :: dr
        class(lo_qpoint_mesh), intent(inout) :: qp
        type(lo_forceconstant_secondorder), intent(inout) :: fc
        type(lo_crystalstructure), intent(inout) :: p
        type(lo_mpi_helper), intent(inout) :: mw
        type(lo_mem_helper), intent(inout) :: mem
        integer, intent(in) :: verbosity
    end subroutine
end interface

contains

!> solve polariton eigenproblem for one q-point
subroutine polariton_eigenproblem_v1(wp,phonon,photon,p,fc,mem,qpoint,qvec,qdirection)
    class(lo_polariton_qpoint), intent(inout) :: wp
    !> phonon
    type(lo_phonon_dispersions_qpoint), intent(in) :: phonon
    !> photon
    type(lo_photon_qpoint), intent(in) :: photon
    !> structure
    type(lo_crystalstructure), intent(in) :: p
    !> forceconstant
    type(lo_forceconstant_secondorder), intent(inout) :: fc
    !> memory helper
    type(lo_mem_helper), intent(inout) :: mem
    !> q-point
    class(lo_qpoint), intent(in), optional :: qpoint
    !> q-points as a raw Cartesian vector
    real(r8), dimension(3), intent(in), optional :: qvec
    !> direction of q-vector
    real(r8), dimension(3), intent(in), optional :: qdirection

    ! Get the proper constants
    real(r8), dimension(3), parameter :: default_direction = [1.0_r8, 0.0_r8, 0.0_r8]
    type(lo_qpoint) :: dummy_qpoint
    real(r8), dimension(3) :: qdir
    complex(r8), dimension(:,:), allocatable :: Zqs,Zqsp,Xss,orig_egv
    complex(r8), dimension(:,:), allocatable :: omega_z_x,omega
    complex(r8), dimension(3,3) :: ieps
    real(r8), dimension(3,3) :: sqrteps,isqrteps
    integer :: nb
    logical :: skipcoupling

    call mem%tick()

    init: block
        ! Number of modes we are to deal with
        nb=p%na*3 + 2

        if (.not. allocated(wp%omega))      allocate (wp%omega(nb))
        if (.not. allocated(wp%U))          allocate (wp%U(nb,nb))
        if (.not. allocated(wp%iU))         allocate (wp%iU(nb,nb))
        if (.not. allocated(wp%theta))      allocate (wp%theta(p%na*3+3,nb))
        if (.not. allocated(wp%V))          allocate (wp%V(p%na*3+3,nb))
        if (.not. allocated(wp%iV))         allocate (wp%iV(p%na*3+3,nb))
        if (.not. allocated(wp%vel))        allocate (wp%vel(3,nb))
        if (.not. allocated(wp%projection)) allocate (wp%projection(nb))
        wp%omega=0.0_r8
        wp%U=0.0_r8
        wp%iU=0.0_r8
        wp%theta=0.0_r8
        wp%V=0.0_r8
        wp%iV=0.0_r8
        wp%vel=0.0_r8
        wp%projection=0.0_r8

        ! Figure out what to do with the q-point
        if (present(qpoint) .and. present(qvec)) then
            call lo_stop_gracefully(['Either provide a q-point, or a q-vector, not both'], &
                                    lo_exitcode_param, __FILE__, __LINE__)
        end if

        ! Is there a direction specified?
        if (present(qdirection)) then
            if (lo_sqnorm(qdirection) .gt. lo_sqtol) then
                qdir = qdirection
                qdir = qdir/norm2(qdir)
            else
                qdir = default_direction
                qdir = qdir/norm2(qdir)
            end if
        else
            qdir = default_direction
            qdir = qdir/norm2(qdir)
        end if

        ! If there is no q-point supplied, construct one from the input vector
        if (present(qvec)) then
            dummy_qpoint%r = qvec - p%bz%gshift(qvec + lo_degenvector)
            call lo_get_small_group_of_qpoint(dummy_qpoint, p)
        elseif ( present(qpoint) ) then
            dummy_qpoint%r = qpoint%r
            call lo_get_small_group_of_qpoint(dummy_qpoint, p)
        else
            call lo_stop_gracefully(['Either provide a q-point or a q-vector.'],lo_exitcode_param, __FILE__, __LINE__)
        end if

        ! We need a reasonable polariton distance scale
        if ( fc%loto%polariton_qmax .lt. -lo_tiny ) then
            call lo_stop_gracefully(['Make sure you have set the polariton distance scale.'],lo_exitcode_param, __FILE__, __LINE__)
        endif

        ! Perhaps we should just copy the bare phonons-photons, and not bother
        ! with the polaritons at all!
        skipcoupling=.false.
        if ( norm2(dummy_qpoint%r) .ge. fc%loto%polariton_qmax ) skipcoupling=.true.
        if ( fc%polar .eqv. .false. ) skipcoupling=.true.
        !skipcoupling=.true.
    end block init

    ! In case our q-vector is "large", we don't bother with calculating
    ! the actual polaritons since the coupling is negligible. The cutoff
    ! is when the bare photons are several times larger than any phonon.
    ! In this case we can just copy things, no need to calculate anthing.
    if ( skipcoupling ) then
        nocoupling: block
            complex(r8) :: c0,c1
            integer :: i,j,iatom,ialpha,iphoton,imu

            do i=1,p%na*3
                wp%omega(i)=phonon%omega(i)
                wp%vel(:,i)=phonon%vel(:,i)
            enddo
            do i=1,2
                wp%omega(p%na*3+i)=photon%omega(i)
                wp%vel(:,p%na*3+i)=photon%vel(:,i)
            enddo

            ! We also need valid eigenvectors!
            wp%U=0.0_r8
            wp%iU=0.0_r8
            do i=1,p%na*3+2
                wp%U(i,i)=1.0_r8
                wp%iU(i,i)=1.0_r8
            enddo

            wp%theta=0.0_r8
            do j=1,p%na*3
                if ( phonon%omega(j) .lt. lo_freqtol ) cycle
                do iatom=1,p%na
                do ialpha=1,3
                    c0=phonon%egv( (iatom-1)*3+ialpha ,j)
                    c1=1.0_r8/sqrt(2.0_r8*p%mass(iatom)*phonon%omega(j))
                    i=(iatom-1)*3+ialpha
                    wp%theta(i,j)=c0*c1
                enddo
                enddo
            enddo

            do iphoton=1,2
                if ( photon%omega(iphoton) .lt. lo_tiny ) cycle
                do imu=1,3
                    i=p%na*3+imu
                    j=p%na*3+iphoton
                    c0=photon%egv(imu,iphoton)
                    c1=-lo_imag*sqrt(photon%omega(iphoton)/2.0_r8)
                    wp%theta(i,j)=c0*c1
                enddo
            enddo

            ! And we can exit early!
            return
        end block nocoupling
    endif

    ! Build the different matrices/matrix elements we will need.
    components: block
        complex(r8) :: c0,c1
        real(r8), dimension(3) :: v0
        real(r8) :: f0
        integer :: imu,inu,i,j,iatom,ialpha,iphoton,imode,jmode

        call mem%allocate(Zqs,[3,3*p%na],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(Zqsp,[2,3*p%na],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(Xss,[3*p%na,3*p%na],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(orig_egv,[3*p%na+3,3*p%na+2],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(omega_z_x,[nb,nb],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(omega,[nb,nb],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)

        Zqs=0.0_r8
        Zqsp=0.0_r8
        Xss=0.0_r8
        orig_egv=0.0_r8
        omega_z_x=0.0_r8
        omega=0.0_r8

        ! First the inverse dielectric tensor, projected onto transverse directions?
        ieps=0.0_r8
        do imu=1,3
        do inu=1,3
            ieps(imu,inu)=ieps(imu,inu) + photon%egv(imu,1)*photon%egv(inu,1)
            ieps(imu,inu)=ieps(imu,inu) + photon%egv(imu,2)*photon%egv(inu,2)
        enddo
        enddo
        !ieps=lo_chop(ieps,1E-13_r8)

        ! and the inverse square root of the volume-weighted dielectric constant
        call square_root_3x3matrix(fc%loto%eps*p%volume*0.25_r8/lo_pi, sqrteps, isqrteps)

        ! Construct a large matrix with eigenvectors for a
        ! coordinate transform to Cartesian space
        orig_egv=0.0_r8
        do j=1,p%na*3
            do iatom=1,p%na
            do ialpha=1,3
                i=(iatom-1)*3+ialpha
                orig_egv(i,j)=phonon%egv( i,j)
            enddo
            enddo
        enddo
        do iphoton=1,2
            j=p%na*3+iphoton
            v0=matmul(sqrteps,photon%egv(:,iphoton))
            do imu=1,3
                i=p%na*3+imu
                orig_egv(i,j)=v0(imu)
            enddo
        enddo

        ! Born-charge matrix elements.
        Zqs=0.0_r8
        do imode=4,p%na*3
            if ( phonon%omega(imode) .lt. lo_tiny ) cycle
            do iatom=1,p%na
            do ialpha=1,3
                c0=phonon%egv( (iatom-1)*3+ialpha ,imode)
                c1=1.0_r8/sqrt(2.0_r8*p%mass(iatom)*phonon%omega(imode))
                do imu=1,3
                    Zqs(imu,imode)=Zqs(imu,imode) + c0*c1*fc%loto%born_effective_charges(ialpha,imu,iatom)
                    !Zqs(imu,imode)=Zqs(imu,imode) + c0*c1*fc%loto%born_effective_charges(imu,ialpha,iatom)
                enddo
            enddo
            enddo
        enddo

        ! Then we build the photon-phonon matrix element thing?
        Zqsp=0.0_r8
        do imode=1,3*p%na
            if ( phonon%omega(imode) .lt. lo_tiny ) cycle
            do iphoton=1,2
                if ( photon%omega(iphoton) .lt. lo_tiny ) cycle
                c0=-lo_imag*sqrt(photon%omega(iphoton)/2.0_r8)
                do imu=1,3
                    Zqsp(iphoton,imode)=Zqsp(iphoton,imode) + c0*photon%egv(imu,iphoton)*Zqs(imu,imode)
                enddo
            enddo
        enddo
        !f0=maxval(abs(Zqsp))*1E-14_r8
        !Zqsp=lo_chop(Zqsp,f0)

        ! And then the self-term thing
        Xss=0.0_r8
        do imode=1,3*p%na
        do jmode=1,3*p%na
            do imu=1,3
            do inu=1,3
                Xss(imode,jmode)=Xss(imode,jmode) + ieps(imu,inu)*conjg(Zqs(imu,imode))*Zqs(inu,jmode)
            enddo
            enddo
        enddo
        enddo
        Xss=Xss*0.5_r8

        ! Combine elements to our constituent matrices
        ! First the matrix with frequencies in the diagonal
        omega=0.0_r8
        do imode=1,p%na*3
            omega(imode,imode) = phonon%omega(imode)
        enddo
        do iphoton=1,2
            omega(p%na*3+iphoton,p%na*3+iphoton) = photon%omega(iphoton)
        enddo
        ! Then the one with the cross-terms
        omega_z_x=0.0_r8
        do imode=1,p%na*3
        do iphoton=1,2
            omega_z_x(imode,p%na*3+iphoton)=2*Zqsp(iphoton,imode)
            omega_z_x(p%na*3+iphoton,imode)=2*conjg( Zqsp(iphoton,imode) )
        enddo
        enddo

        do imode=1,p%na*3
        do jmode=1,p%na*3
            omega_z_x(imode,jmode)=4*Xss(imode,jmode)
        enddo
        enddo
        omega_z_x=omega_z_x+omega
    end block components

    diag: block
        complex(r8), dimension(:), allocatable :: complex_eigenvalue
        complex(r8), dimension(:,:), allocatable :: cm0,cm1,cm2,cm5
        complex(r8), dimension(:,:), allocatable :: vl,vr
        complex(r8), dimension(3) :: cv0
        complex(r8) :: c0,c1
        real(r8), dimension(3,3) :: m0
        real(r8), dimension(3) :: v0
        real(r8), dimension(:), allocatable :: eigenvalues
        real(r8) :: f0,f1
        integer, dimension(:), allocatable :: di
        integer :: i,j,k,iatom,ialpha,imu,iz

        call mem%allocate(cm0,[nb,nb],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(vl,[nb,nb],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(vr,[nb,nb],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(complex_eigenvalue,nb,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(eigenvalues,nb,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(di,nb,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        cm0=0.0_r8
        vl=0.0_r8
        vr=0.0_r8
        complex_eigenvalue=0.0_r8
        eigenvalues=0.0_r8
        di=0

        ! Build the matrix to diagonalize
        call lo_gemm(omega,omega_z_x,cm0)
        ! Then we diagonalize
        call lo_zgeev(cm0,complex_eigenvalue,vl,vr)
        ! Store eigenvalues
        eigenvalues=real(complex_eigenvalue,r8)
        eigenvalues=lo_negsqrt(eigenvalues)
        eigenvalues=lo_chop(eigenvalues,lo_freqtol)
        call lo_qsort(eigenvalues,di)

        ! This might sort out the U-vectors
        do i=1,3*p%na+2
            j=di(i)
            wp%omega(i)=eigenvalues(i)
            wp%U(:,i)=vr(:,j)
            !wp%U(:,i)=vl(:,j)
        enddo

        !call lo_complex_gram_schmidt(wp%U)
        call lo_invert_complex_matrix(wp%U,wp%iU)

        ! And intermediate cleanup:
        call mem%deallocate(cm0,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(vl,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(vr,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(complex_eigenvalue,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(eigenvalues,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(di,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)

        ! Once more, with feeling this time.
        call mem%allocate(cm0,[nb,nb],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(cm1,[nb,3*p%na+3],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(cm2,[3*p%na+3,3*p%na+3],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        !call mem%allocate(cm3,[3*p%na+3,nb],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        !call mem%allocate(cm4,[3*p%na+3,nb],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(cm5,[3*p%na+3,3*p%na+3],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(vl,[3*p%na+3,3*p%na+3],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(vr,[3*p%na+3,3*p%na+3],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)

        call mem%allocate(complex_eigenvalue,3*p%na+3,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(eigenvalues,3*p%na+3,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(di,3*p%na+3,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)

        cm0=0.0_r8
        cm1=0.0_r8
        cm2=0.0_r8
        !cm3=0.0_r8
        !cm4=0.0_r8
        vl=0.0_r8
        vr=0.0_r8
        complex_eigenvalue=0.0_r8
        eigenvalues=0.0_r8
        di=0

        ! Build matrix in phonon/photon space
        call lo_gemm(omega,omega_z_x,cm0)
        ! Transform to Cartesian space
        call lo_gemm(cm0,orig_egv,cm1,transb='C')
        call lo_gemm(orig_egv,cm1,cm2)
        ! Diagonalize
        call lo_zgeev(cm2,complex_eigenvalue,vl,vr)

        ! Store eigenvalues
        eigenvalues=real(complex_eigenvalue,r8)
        eigenvalues=lo_negsqrt(eigenvalues)
        eigenvalues=lo_chop(eigenvalues,lo_freqtol)
        call lo_qsort(eigenvalues,di)

        !         write(*,*) 'qv',qpoint%r
        ! do i=1,size(vl,2)
        !     j=di(i)
        !     write(*,"(I3,11(1X,F12.6))") di(i),eigenvalues(i)*1E3_r8,real(complex_eigenvalue(j),r8)*1E6_r8,real(vl(:,j),r8)
        ! enddo

        ! Locate longitudinal mode?
        if ( norm2(dummy_qpoint%r) .gt. 1E-12_r8 ) then
            v0=dummy_qpoint%r/norm2(dummy_qpoint%r)
        else
            v0=qdir
        endif

        iz=-1
        f0=-lo_huge
        do i=1,size(eigenvalues)
            if ( eigenvalues(i) .gt. lo_freqtol ) cycle
            cv0=vl(3*p%na+1:3*p%na+3,i)
            f1=abs(dot_product(cv0,v0))
            if ( f1 .gt. f0 ) then
                iz=i
                f0=f1
            endif
        enddo

        ! Find the first that is exactly zero
        ! f0=lo_huge
        ! iz=-1
        ! do i=1,size(eigenvalues)
        !     if ( abs(eigenvalues(i)) .lt. f0 ) then
        !         f0=abs(eigenvalues(i))
        !         iz=i
        !     endif
        ! enddo

! write(*,*) 'iz',iz

        ! Store eigenvectors
        wp%V=0.0_r8
        k=0
        do i=1,3*p%na+3
            if ( i .eq. iz ) cycle
            k=k+1
            j=di(i)
            wp%V(:,k)=vl(:,j)
        enddo

! do i=1,size(wp%V,2)
!     j=di(i)
!     write(*,"(I3,11(1X,F12.6))") di(i),eigenvalues(i+1)*1E3_r8,wp%omega(i)*1E3_r8,real(wp%V(:,i),r8)
! enddo

! stop

        ! j=0
        ! do i=1,3*p%na+2
        !     j=di(i+1)
        !     wp%V(:,i)=vl(:,j)
        ! enddo
        ! call lo_complex_gram_schmidt(wp%V)

        ! write(*,*) 'phonon'
        ! do i=1,3*p%na
        !     write(*,*) i,phonon%omega(i)
        ! enddo

        ! Store inverse of eigenvectors. First sort them in the right order.
        do i=1,3*p%na+3
            j=di(i)
            cm2(:,i)=vl(:,j)
            !cm2(:,i)=vr(:,j)
        enddo
        ! Transpose/conjugate
        cm5=transpose(conjg(cm2))
        ! Invert
        call lo_invert_complex_matrix(cm5, cm2)
        ! Store the reasonable ones?
        do i=1,3*p%na+2
            wp%iV(:,i)=cm2(:,i+1)
        enddo

        ! Calculate the projection, i.e. how to separate
        ! into phonons/photons
        wp%projection=0.0_r8
        do i=1,3*p%na+2
            cv0=wp%V(p%na*3+1:p%na*3+3,i)
            !cv0=matmul(isqrteps,cv0)
            !wp%projection(i)=abs(dot_product(cv0,cv0))
            wp%projection(i)=abs(dot_product(cv0,matmul(ieps,cv0)))
        enddo
        wp%projection=2*wp%projection/sum(wp%projection)

        ! do i=1,3*p%na+2
        !     wp%projection(i)=abs(dot_product(wp%V(1:p%na*3,i),wp%V(1:p%na*3,i)))
        !     !write(*,*) 'raw',i,lo_chop(wp%projection(i),1E-10_r8),wp%omega(i),eigenvalues(i)
        ! enddo
        ! wp%projection=1.0_r8-wp%projection
        ! wp%projection=max(wp%projection,0.0_r8)
        ! wp%projection=min(wp%projection,1.0_r8)
! write(*,*) 'sum',sum(wp%projection)

        !wp%projection=2*wp%projection/sum(wp%projection)
        !wp%projection=max(1.0_r8 - wp%projection,0.0_r8)
        !wp%projection=max(1.0_r8 - wp%projection,0.0_r8)

        ! Adjust eigenvectors to have proper dimensions
        wp%theta=0.0_r8
        do j=1,p%na*3+2
            if ( wp%omega(j) .lt. lo_freqtol ) cycle
            do iatom=1,p%na
            do ialpha=1,3
                i=(iatom-1)*3+ialpha
                c0=wp%V( i,j)
                c1=1.0_r8/sqrt(2.0_r8*p%mass(iatom)*wp%omega(j))
                wp%theta(i,j)=c0*c1
            enddo
            enddo
            do imu=1,3
                i=p%na*3+imu
                cv0(imu)=wp%V( i,j)
            enddo
            cv0=matmul(isqrteps,cv0)
            do imu=1,3
                i=p%na*3+imu
                c0=cv0(imu)
                c1=-lo_imag*sqrt(wp%omega(j)/2.0_r8)
                wp%theta(i,j)=c0*c1
            enddo
        enddo

        call mem%deallocate(cm0,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(cm1,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(cm2,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(cm5,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(vl,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(vr,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(complex_eigenvalue,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(eigenvalues,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%deallocate(di,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    end block diag

    ! We also want the group velocities, always a sensible thing to have.
    ! It will be handled slightly differently depending on degeneracies.
    ! A little tedious, but you need to do degenerate perturbation theory
    ! in case of degenerate modes.
    groupvelocity: block
        logical, dimension(:), allocatable :: modefixed
        complex(r8), dimension(:,:,:), allocatable :: dHdq
        complex(r8), dimension(:,:), allocatable :: cm0
        complex(r8), dimension(:), allocatable :: cv0,cv1
        real(r8), dimension(:), allocatable :: dv0
        integer, dimension(:), allocatable :: degeneracy
        integer :: i,j,ii,jj,imode,jmode,ialpha,ctr

        ! First we get the derivatives of the Hamiltonian wrt q.
        allocate(dHdq(nb,nb,3))
        allocate(cm0(p%na*3+2,p%na*3+2))
        dHdq=0.0_r8
        cm0=0.0_r8
        do ialpha=1,3
            cm0=0.0_r8
            do i=1,p%na*3
                cm0(i,i)=phonon%vel(ialpha,i)
            enddo
            do i=1,2
                cm0(p%na*3+i,p%na*3+i)=photon%vel(ialpha,i)
            enddo
            call lo_gemm(omega,cm0,dHdq(:,:,ialpha))
            call lo_gemm(cm0,omega_z_x,dHdq(:,:,ialpha),beta=cmplx(1.0_r8,0.0_r8,r8))
        enddo
        deallocate(cm0)

        allocate(modefixed(nb))
        allocate(degeneracy(nb))
        allocate(cv0(p%na*3+2))
        allocate(cv1(p%na*3+2))
        modefixed=.false.
        degeneracy=0
        cv0=0.0_r8
        cv1=0.0_r8

        do imode=1,nb
            if ( modefixed(imode) ) cycle

            ! Count how many modes are degenerate with this mode
            ctr=0
            degeneracy=0
            do jmode=imode,nb
                if ( abs(wp%omega(jmode)-wp%omega(imode)) .lt. lo_freqtol/100.0_r8 ) then
                    ctr=ctr+1
                    degeneracy(ctr)=jmode
                endif
            enddo

            if ( ctr .eq. 1 ) then
                cv1=conjg( wp%iU(imode,:) )
                ! Not degenerate, just straight HF
                if ( wp%omega(imode) .lt. lo_freqtol ) then
                    wp%vel(:,imode)=0.0_r8
                else
                    do ialpha=1,3
                        call lo_gemv(dHdq(:,:,ialpha),wp%U(:,imode),cv0)
                        wp%vel(ialpha,imode)=real( dot_product(cv1,cv0), r8)
                    enddo
                    wp%vel(:,imode)=wp%vel(:,imode)/wp%omega(imode)
                endif
                modefixed(imode)=.true.
            else
                ! Actually degenerate, need to do the eigenvalue thing.
                allocate(cm0(ctr,ctr))
                allocate(dv0(ctr))
                cm0=0.0_r8
                dv0=0.0_r8

                if ( wp%omega(imode) .lt. lo_freqtol ) then
                    do i=1,ctr
                        ii=degeneracy(i)
                        wp%vel(:,ii)=0.0_r8
                        modefixed(ii)=.true.
                    enddo
                else
                    do ialpha=1,3
                        do i=1,ctr
                            ii=degeneracy(i)
                            cv1=conjg( wp%iU(ii,:) )
                            do j=i,ctr
                                jj=degeneracy(j)
                                call lo_gemv(dHdq(:,:,ialpha),wp%U(:,jj),cv0)
                                cm0(i,j)=dot_product(cv1,cv0)
                                if ( i .ne. j ) cm0(j,i)=conjg(cm0(i,j))
                            enddo
                        enddo
                        call lo_zheev(cm0,dv0,jobz='V',info=i)
                        do i=1,ctr
                            ii=degeneracy(i)
                            wp%vel(ialpha,ii)=sum(dv0)/real(ctr,r8)
                        enddo
                    enddo
                    do i=1,ctr
                        ii=degeneracy(i)
                        wp%vel(:,ii)=wp%vel(:,ii)/wp%omega(ii)
                        modefixed(ii)=.true.
                    enddo
                endif

                deallocate(cm0)
                deallocate(dv0)
            endif
        enddo
    end block groupvelocity

    ! Slight cleanup
    call mem%deallocate(Zqs,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    call mem%deallocate(Zqsp,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    call mem%deallocate(Xss,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    call mem%deallocate(orig_egv,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    call mem%deallocate(omega_z_x,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    call mem%deallocate(omega,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)

    call mem%tock(__FILE__,__LINE__)
end subroutine

!> solve photon eigenproblem for one q-point
subroutine photon_eigenproblem(wp,p,fc,qpoint,qvec,qdirection)
    !> photon eigenvalues/eigenvectors
    class(lo_photon_qpoint), intent(inout) :: wp
    !> structure
    type(lo_crystalstructure), intent(in) :: p
    !> forceconstant
    type(lo_forceconstant_secondorder), intent(inout) :: fc
    !> q-point
    class(lo_qpoint), intent(in), optional :: qpoint
    !> q-points as a raw Cartesian vector
    real(r8), dimension(3), intent(in), optional :: qvec
    !> q-direction
    real(r8), dimension(3), intent(in), optional :: qdirection

    ! Get the proper constants
    real(r8), dimension(3), parameter :: default_direction = [1.0_r8, 0.0_r8, 0.0_r8]
    real(r8), parameter :: eps0=1.0_r8/4.0_r8/lo_pi
    real(r8), parameter :: c0=lo_c_ms*1E10_r8*lo_A_to_bohr/lo_time_s_to_au
    real(r8), parameter :: mu0=4.0_r8*lo_pi/c0/c0
    real(r8), dimension(3) :: kvec,qdir

    init: block
        ! Really basic sanity tests. Will make more when I think of it.
        if (p%na .ne. fc%na) then
            call lo_stop_gracefully(['Different number of atoms in structure and forceconstant.'], &
                                    lo_exitcode_param, __FILE__, __LINE__)
        end if

        ! Figure out what to do with the q-point
        if (present(qpoint) .and. present(qvec)) then
            call lo_stop_gracefully(['Either provide a q-point, or a q-vector, not both'], &
                                    lo_exitcode_param, __FILE__, __LINE__)
        end if

        ! If there is no q-point supplied, construct one from the input vector
        if (present(qvec)) then
            kvec=qvec
        elseif ( present(qpoint) ) then
            kvec=qpoint%r
        else
            call lo_stop_gracefully(['Provide a q-point or a q-vector.'],lo_exitcode_param, __FILE__, __LINE__)
        end if

        ! Is there a direction specified?
        if (present(qdirection)) then
            if (lo_sqnorm(qdirection) .gt. lo_sqtol) then
                qdir = qdirection
            else
                call lo_stop_gracefully(['A q-direction needs to be nonzero.'],lo_exitcode_param, __FILE__, __LINE__)
            end if
        else
            qdir = default_direction
        end if
        qdir = qdir/norm2(qdir)

        ! Set things to nothing
        wp%omega = 0.0_r8
        wp%egv = 0.0_r8
        wp%vel = 0.0_r8

        ! If the q-vector is zero, suppose we are done here?
        ! Or should I do something with the eigenvectors?
        !if ( norm2(kvec) .lt. lo_tiny ) return
    end block init

    eigenproblem: block
        real(r8), dimension(3,3) :: muk,eps
        real(r8), dimension(3,3) :: mk,mu
        real(r8), dimension(3,3) :: raw_eigenvector
        real(r8), dimension(3) :: raw_eigenvalue
        real(r8) :: kx,ky,kz,f0,f1
        integer, dimension(3) :: di
        integer :: i,j,k

        !call photon_muk_eps_matrices(kvec,p,fc,muk,eps)
        if ( norm2(kvec) .lt. lo_tiny ) then
            kx=qdir(1)*lo_twopi
            ky=qdir(2)*lo_twopi
            kz=qdir(3)*lo_twopi
        else
            kx=kvec(1)*lo_twopi
            ky=kvec(2)*lo_twopi
            kz=kvec(3)*lo_twopi
        endif
        mk(:,1)=[0.0_r8,-kz,ky]
        mk(:,2)=[kz,0.0_r8,-kx]
        mk(:,3)=[-ky,kx,0.0_r8]
        ! \mu^{BB}
        mu=0.0_r8
        do i=1,3
            mu(i,i)=1.0_r8/mu0
        enddo
        ! \mu^{BB}_{k}
        muk=matmul(matmul(transpose(mk),mu),mk)
        ! \eps
        eps=fc%loto%eps*eps0
        ! Add volumes so that my units make sense in the end?
        muk=muk*p%volume
        eps=eps*p%volume

        raw_eigenvector=muk
        call lo_dsygvd(raw_eigenvector,eps,raw_eigenvalue,jobz='V')

        if ( norm2(kvec) .gt. lo_tiny ) then
            ! Store eigenvalues/vectors
            call lo_qsort(raw_eigenvalue,di)

            ! Sanity check that the first one is small? Should cover most cases.
            if ( abs(raw_eigenvalue(1)) .gt. lo_sqtol ) then
                call lo_stop_gracefully(['Imaginary photon, makes no sense at all.'],lo_exitcode_param, __FILE__, __LINE__)
            endif

            ! And store the results
            do i=1,2
                j=di(i+1)
                wp%omega(i)=sqrt(raw_eigenvalue(i+1))
                wp%egv(:,i)=raw_eigenvector(:,j)
            enddo
            wp%egv(:,3)=raw_eigenvector(:,di(1))
        else

            ! Means we are at Gamma. But we still need sensible eigenvectors!
            ! Check which eigenvector is longitudinal!
            eps=fc%loto%eps*eps0
            f1=-lo_huge
            do i=1,3
                f0=abs( dot_product(qdir,matmul(eps,raw_eigenvector(:,i))) )
                if ( f0 .ge. f1 ) then
                    f1=f0
                    j=i
                endif
            enddo

            k=0
            do i=1,3
                if ( i .eq. j ) cycle
                k=k+1
                wp%egv(:,k)=raw_eigenvector(:,i)
            enddo

            wp%egv(:,3)=raw_eigenvector(:,j)

            mu=0.0_r8
            do k=1,3
                do i=1,3
                do j=1,3
                    mu(i,j)=mu(i,j) + wp%egv(i,k)*wp%egv(j,k)
                enddo
                enddo
            enddo
            wp%omega=0.0_r8
        endif
    end block eigenproblem

    ! Makes sense to have a group velocity.
    groupvel: block
        real(r8), dimension(3,3) :: mk,mu
        real(r8), dimension(3,3,3) :: dmda
        real(r8), dimension(3) :: v0
        real(r8) :: kx,ky,kz
        integer :: i,ialpha

        ! I'm reasonably sure that it's just q. Should be
        ! independent of omega and k, that's for sure.

        if ( norm2(kvec) .lt. lo_tiny ) then
            kx=qdir(1)*lo_twopi
            ky=qdir(2)*lo_twopi
            kz=qdir(3)*lo_twopi
        else
            kx=kvec(1)*lo_twopi
            ky=kvec(2)*lo_twopi
            kz=kvec(3)*lo_twopi
        endif
        mk(:,1)=[0.0_r8,-kz,ky]
        mk(:,2)=[kz,0.0_r8,-kx]
        mk(:,3)=[-ky,kx,0.0_r8]
        mu=0.0_r8
        do i=1,3
            mu(i,i)=1.0_r8/mu0
        enddo

        ! Get derivatives w.r.t. k
        dmda=0.0_r8
        dmda(:,1,1)=[0.0_r8,0.0_r8,0.0_r8]
        dmda(:,2,1)=[0.0_r8,0.0_r8,-1.0_r8]
        dmda(:,3,1)=[0.0_r8,1.0_r8,0.0_r8]

        dmda(:,1,2)=[0.0_r8,0.0_r8,1.0_r8]
        dmda(:,2,2)=[0.0_r8,0.0_r8,0.0_r8]
        dmda(:,3,2)=[-1.0_r8,0.0_r8,0.0_r8]

        dmda(:,1,3)=[0.0_r8,-1.0_r8,0.0_r8]
        dmda(:,2,3)=[1.0_r8,0.0_r8,0.0_r8]
        dmda(:,3,3)=[0.0_r8,0.0_r8,0.0_r8]
        do ialpha=1,3
            dmda(:,:,ialpha)=matmul(matmul(transpose(dmda(:,:,ialpha)),mu),mk) + matmul(matmul(transpose(mk),mu),dmda(:,:,ialpha))
        enddo

        if ( abs(wp%omega(1)-wp%omega(2)) .lt. lo_freqtol ) then
            ! Degenerate photons, need to deal with that.
            v0=0.0_r8
            do ialpha=1,3
                do i=1,2
                    v0(ialpha)=v0(ialpha) + 0.5_r8*dot_product(wp%egv(:,i),matmul(dmda(:,:,ialpha),wp%egv(:,i)))
                enddo
            enddo
            v0=v0*0.5_r8*p%volume/eps0
            do i=1,2
                if ( wp%omega(i) .gt. lo_tiny ) then
                    wp%vel(:,i)=v0*0.5_r8/wp%omega(i)
                else
                    wp%vel(:,i)=0.0_r8
                endif
            enddo
        else
            ! Not degenerate, simple enough
            do i=1,2
                do ialpha=1,3
                    v0(ialpha)=0.5_r8*dot_product(wp%egv(:,i),matmul(dmda(:,:,ialpha),wp%egv(:,i)))
                enddo
                v0=v0*p%volume/eps0
                if ( wp%omega(i) .gt. lo_tiny ) then
                    wp%vel(:,i)=v0*0.5_r8/wp%omega(i)
                else
                    wp%vel(:,i)=0.0_r8
                endif
            enddo
        endif

    end block groupvel

end subroutine

!> Figure out what the largest meaningful q is to care about polaritons
subroutine lo_set_polariton_scale(fc,p,mem)
    !> forceconstant
    class(lo_forceconstant_secondorder), intent(inout) :: fc
    !> crystal structure
    type(lo_crystalstructure), intent(inout) :: p
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem

    real(r8), parameter :: desired_ratio=8.0_r8
    real(r8), parameter :: tol=1E-3_r8
    integer, parameter :: maxiter=1000
    type(lo_brent_helper) :: bt
    type(lo_qpoint) :: qp
    type(lo_phonon_dispersions_qpoint) :: phonon
    type(lo_photon_qpoint) :: photon
    integer, parameter :: n=12
    real(r8), dimension(3,n) :: r0
    real(r8) :: x0,x1,y0,y1,x,y,f0
    integer :: i,iter

    call lo_points_on_sphere(r0)

    x0=p%bz%rmin*1E-8_r8
    x1=p%bz%rmin/2

    ! Calculate polariton/phonon ratio?
    y1=0.0_r8
    do i=1,n
        qp%r=x1*r0(:,i)
        call phonon%generate(fc, p, mem, qp)
        call photon%generate(p, fc, qp)
        f0=maxval(photon%omega)/maxval(phonon%omega)
        y1=max(y1,f0)
    enddo
    y1=y1-desired_ratio

    y0=0.0_r8
    do i=1,n
        qp%r=x0*r0(:,i)
        call phonon%generate(fc, p, mem, qp)
        call photon%generate(p, fc, qp)
        f0=maxval(photon%omega)/maxval(phonon%omega)
        y0=max(y0,f0)
    enddo
    y0=y0-desired_ratio


    call bt%init(x0,x1,y0,y1,tol)
    x=bt%current_x()
    y=bt%current_y()
    do iter=1,maxiter
        ! Check for convergence
        if ( abs(bt%current_y()) .lt. tol ) then
            fc%loto%polariton_qmax=bt%current_x()
            exit
        endif
        x=bt%next_x()
        ! evaluate function
        y=0.0_r8
        do i=1,n
            qp%r=x*r0(:,i)
            call phonon%generate(fc, p, mem, qp)
            call photon%generate(p, fc, qp)
            f0=maxval(photon%omega)/maxval(phonon%omega)
            y=max(y,f0)
        enddo
        y=y-desired_ratio

        ! update
        call bt%update(x, y)
        if ( iter .gt. 200 ) then
            call lo_stop_gracefully(['Brents method does not converge'],lo_exitcode_param,__FILE__,__LINE__)
        endif
    enddo

end subroutine

!> Matrix inversion.
subroutine lo_invert_complex_matrix(A,iA)
    !> matrix to invert
    complex(r8), dimension(:,:), intent(in) :: A
    !> inverse of matrix
    complex(r8), dimension(:,:), intent(out) :: iA

    complex(r8), dimension(:), allocatable :: work
    integer, dimension(:), allocatable :: ipiv
    integer :: n,i

    n=size(A,1)
    ! Some safety checks
    ! Some workspace
    allocate(work(n))
    allocate(ipiv(n))
    iA=A
    work=0.0_r8
    ipiv=0
    call zgetrf(n,n,iA,n,ipiv,i)
    call zgetri(n,iA,n,ipiv,work,n,i)
    deallocate(work)
    deallocate(ipiv)
end subroutine

!> measure size once packed into a character buffer.
function polariton_qpoint_size_packed(p) result(mem)
    !> one qpoint from the dispersions
    class(lo_polariton_qpoint), intent(in) :: p
    !> memory in bytes
    integer :: mem

    mem = 0
    if ( allocated(p%omega      ) ) mem=mem + storage_size(p%omega      )*size(p%omega      )/8
    if ( allocated(p%U          ) ) mem=mem + storage_size(p%U          )*size(p%U          )/8
    if ( allocated(p%iU         ) ) mem=mem + storage_size(p%iU         )*size(p%iU         )/8
    if ( allocated(p%theta      ) ) mem=mem + storage_size(p%theta      )*size(p%theta      )/8
    if ( allocated(p%vel        ) ) mem=mem + storage_size(p%vel        )*size(p%vel        )/8
    if ( allocated(p%projection ) ) mem=mem + storage_size(p%projection )*size(p%projection )/8
end function

!> pack a phonon dispersion q-point to mpi character buffer
subroutine pack_polariton_qpoint(p, buf, pos, mw)
    !> one qpoint from the dispersions
    class(lo_polariton_qpoint), intent(in) :: p
    !> buffer to pack to
    character, dimension(:), intent(inout) :: buf
    !> current position in buffer
    integer, intent(inout) :: pos
    !> MPI helper
    type(lo_mpi_helper), intent(inout) :: mw

    if ( allocated(p%omega      ) ) call mw%pack(p%omega      ,buf,pos)
    if ( allocated(p%U          ) ) call mw%pack(p%U          ,buf,pos)
    if ( allocated(p%iU         ) ) call mw%pack(p%iU         ,buf,pos)
    if ( allocated(p%theta      ) ) call mw%pack(p%theta      ,buf,pos)
    if ( allocated(p%vel        ) ) call mw%pack(p%vel        ,buf,pos)
    if ( allocated(p%projection ) ) call mw%pack(p%projection ,buf,pos)
end subroutine

!> pack a phonon dispersion q-point to mpi character buffer
subroutine unpack_polariton_qpoint(p, buf, pos, mw)
    !> one qpoint from the dispersions
    class(lo_polariton_qpoint), intent(inout) :: p
    !> buffer to unpack from
    character, dimension(:), intent(in) :: buf
    !> current position in buffer
    integer, intent(inout) :: pos
    !> MPI helper
    type(lo_mpi_helper), intent(inout) :: mw

    if ( allocated(p%omega      ) ) call mw%unpack(p%omega      ,buf,pos)
    if ( allocated(p%U          ) ) call mw%unpack(p%U          ,buf,pos)
    if ( allocated(p%iU         ) ) call mw%unpack(p%iU         ,buf,pos)
    if ( allocated(p%theta      ) ) call mw%unpack(p%theta      ,buf,pos)
    if ( allocated(p%vel        ) ) call mw%unpack(p%vel        ,buf,pos)
    if ( allocated(p%projection ) ) call mw%unpack(p%projection ,buf,pos)
end subroutine

function polariton_dispersions_size_in_mem(dr) result(mem)
    !> dispersions
    class(lo_polariton_dispersions), intent(in) :: dr
    !> memory in bytes
    integer :: mem

    integer :: i

    mem=0
    mem=mem+storage_size(dr)
    if ( allocated(dr%default_smearing) ) mem=mem+storage_size(dr%default_smearing)*size(dr%default_smearing)
    mem=mem/8

    if ( allocated(dr%iq) ) then
        do i=1,size(dr%iq)
            mem=mem+dr%iq(i)%size_in_mem()
        enddo
    endif
    if ( allocated(dr%aq) ) then
        do i=1,size(dr%aq)
            mem=mem+dr%aq(i)%size_in_mem()
        enddo
    endif
end function

function polariton_qpoint_size_in_mem(p) result(mem)
    !> one qpoint from the dispersions
    class(lo_polariton_qpoint), intent(in) :: p
    !> memory in bytes
    integer :: mem

    mem = 0
    mem = mem + storage_size(p)
    if ( allocated(p%omega      ) ) mem=mem + storage_size(p%omega      )*size(p%omega      )
    if ( allocated(p%U          ) ) mem=mem + storage_size(p%U          )*size(p%U          )
    if ( allocated(p%iU         ) ) mem=mem + storage_size(p%iU         )*size(p%iU         )
    if ( allocated(p%theta      ) ) mem=mem + storage_size(p%theta      )*size(p%theta      )
    if ( allocated(p%vel        ) ) mem=mem + storage_size(p%vel        )*size(p%vel        )
    if ( allocated(p%projection ) ) mem=mem + storage_size(p%projection )*size(p%projection )
    mem=mem/8
end function

!> general complex eigenproblem
subroutine lo_zgeev(a,w,vl,vr,info)
    complex(r8), intent(inout), dimension(:,:) :: a
    complex(r8), intent(out), dimension(:) :: w
    complex(r8), intent(out), dimension(:,:) :: vl
    complex(r8), intent(out), dimension(:,:) :: vr
    integer, intent(out), optional :: info

    character(len=4), parameter :: srname = 'GEEV'
    character(len=1) :: jobvl,jobvr
    integer :: n,lda,ldvl,ldvr,lwork,l_stat_alloc,l_stat_dealloc,o_info
    complex(r8), allocatable :: work(:)
    real(r8), allocatable :: rwork(:)
    complex(r8) :: s_work(1)

    jobvl = 'V'
    jobvr = 'V'
    lda = max(1,size(a,1))
    ldvl = max(1,size(vl,1))
    ldvr = max(1,size(vr,1))
    n = size(a,2)
    l_stat_alloc = 0
    allocate(rwork(2*n), stat=l_stat_alloc)
    lwork = -1
    call zgeev(jobvl,jobvr,n,a,lda,w,vl,ldvl,vr,ldvr,s_work,lwork,rwork,o_info)

    if ( o_info == 0 ) then
        !lwork = s_work(1)
        lwork = int(s_work(1))
        if(l_stat_alloc==0) then
            allocate(work(lwork), stat=l_stat_alloc)
        endif
        if(l_stat_alloc==0) then
            call zgeev(jobvl,jobvr,n,a,lda,w,vl,ldvl,vr,ldvr,work,lwork,rwork,o_info)
        else
            o_info = -1000
        endif
        deallocate(work, stat=l_stat_dealloc)
    endif
    deallocate(rwork, stat=l_stat_dealloc)
    ! error
    if(present(info)) then
        info = o_info
    elseif(o_info <= -1000) then
        call xerbla(srname,-o_info)
    endif
end subroutine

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
