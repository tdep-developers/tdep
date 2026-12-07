module lo_interpolate_polariton
!! Calculate self-energies on a 2D grid
use konstanter, only: r8, i8, lo_iou, lo_sqtol, lo_freqtol, lo_exitcode_param, lo_huge, lo_imag, lo_frequency_Hartree_to_THz,lo_frequency_THz_to_Hartree
use gottochblandat, only: walltime,lo_linear_interpolation,lo_looptimer,lo_progressbar,lo_progressbar_init,lo_linspace,open_file,lo_cross,lo_chop,lo_gauss
use mpi_wrappers, only: lo_mpi_helper, lo_stop_gracefully
use lo_memtracker, only: lo_mem_helper
use lo_timetracker, only: lo_timer
use type_crystalstructure, only: lo_crystalstructure
use type_forceconstant_secondorder, only: lo_forceconstant_secondorder
use type_forceconstant_thirdorder, only: lo_forceconstant_thirdorder
use type_forceconstant_fourthorder, only: lo_forceconstant_fourthorder
use lo_dielectric_interaction, only: lo_dielectric_tensor
use type_qpointmesh, only: lo_qpoint_mesh, lo_get_small_group_of_qpoint, lo_qpoint
use lo_phonon_bandstructure_on_path, only: lo_phonon_bandstructure
use type_phonon_dispersions, only: lo_phonon_dispersions,lo_phonon_dispersions_qpoint
use geometryfunctions, only: lo_plane
use type_blas_lapack_wrappers, only: lo_gemm
use type_symmetryoperation, only: lo_eigenvector_transformation_matrix
use hdf5_wrappers, only: lo_hdf5_helper

use options, only: lo_opts
use lo_polariton_dispersion_relations, only: lo_set_polariton_scale,lo_polariton_dispersions,lo_polariton_qpoint,lo_photon_qpoint
use lo_polariton_bandstructure_on_path, only: lo_polariton_bandstructure
use lineshape_helper, only: lo_spectralfunction_helper,evaluate_spectral_function
use lo_dielectric, only: lo_dielectric_response
use lo_polariton_selfenergy, only: lo_polariton_gf
use lo_phonon_selfenergy, only: lo_phonon_gf

implicit none
private
public :: interpolate_to_path
public :: interpolate_hyperbolic

type lo_polariton_selfenergy_interpolation
    !> energy axis
    real(r8), dimension(:), allocatable :: energy_axis
    !> complex self-energy?
    complex(r8), dimension(:,:,:), allocatable :: sigma0
end type

contains

subroutine interpolate_hyperbolic(p,pgf,fc,isoenergy,nq,mw,mem)
    !> structure
    type(lo_crystalstructure), intent(in) :: p
    !> phonon self-energy
    type(lo_phonon_gf), intent(in) :: pgf
    !> second order force constant
    type(lo_forceconstant_secondorder), intent(inout) :: fc
    !> isoenergies
    real(r8), dimension(:), intent(in) :: isoenergy
    !> number of points in xy plane
    integer, intent(in) :: nq
    !> mpi helper
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem

    real(r8), dimension(:), allocatable :: dx
    type(lo_polariton_selfenergy_interpolation) :: igf
    type(lo_plane) :: plane
    real(r8), dimension(:,:,:), allocatable :: gz
    integer :: n_energy

    init: block
        real(r8), dimension(3) :: v0,v1

        ! Create the interpolation helper thingy?
        call generate_phonon_interpolation(igf,p,pgf,mw)

        v0=[0.0_r8,1.0_r8,0.0_r8]
        v0=matmul(p%reciprocal_latticevectors,v0)
        v1=0.0_r8

        call plane%generate(point=v1,normal=v0)

        allocate(dx(nq))
        call lo_linspace(-1.0_r8,1.0_r8,dx)
        ! Scale the distance somehow?
        !dx=dx*fc%loto%polariton_qmax*0.375_r8 ! Good for Ga2O3
        dx=dx*fc%loto%polariton_qmax*1.0_r8 ! GaN maybe?

        ! So the normal is in [0 1 0]-direction in reciprocal space
        if (mw%talk) then
            write(*,*) 'Definition of surface, Cartesian'
            write (lo_iou, *) 'normal:',plane%normal
            write (lo_iou, *) '    v1:',plane%v1
            write (lo_iou, *) '    v2:',plane%v2
            write(*,*) 'Definition of surface, fractional'
            write (lo_iou, *) 'normal:',matmul(p%inv_reciprocal_latticevectors,plane%normal)
            write (lo_iou, *) '    v1:',matmul(p%inv_reciprocal_latticevectors,plane%v1)
            write (lo_iou, *) '    v2:',matmul(p%inv_reciprocal_latticevectors,plane%v2)
            write(*,*) 'Definition of surface, fractional, with length'
            write (lo_iou, *) 'normal:',matmul(p%inv_reciprocal_latticevectors,plane%normal)
            write (lo_iou, *) '    v1:',matmul(p%inv_reciprocal_latticevectors,plane%v1)*fc%loto%polariton_qmax*0.5_r8
            write (lo_iou, *) '    v2:',matmul(p%inv_reciprocal_latticevectors,plane%v2)*fc%loto%polariton_qmax*0.5_r8
        end if

        n_energy=size(isoenergy)
        allocate(gz(nq,nq,n_energy))
        gz=0.0_r8
    end block init

    interp: block
        integer, parameter :: nsmear=1
        type(lo_hdf5_helper) :: h5
        type(lo_qpoint) :: qpoint
        type(lo_phonon_dispersions_qpoint) :: phonon
        type(lo_photon_qpoint) :: photon
        type(lo_polariton_qpoint) :: polariton
        real(r8), dimension(:,:,:), allocatable :: buf_om,buf_gp,buf_sp
        real(r8), dimension(:,:,:,:), allocatable :: buf_gr,buf_gi
        real(r8), dimension(:,:,:,:), allocatable :: buf_sr,buf_si
        real(r8), dimension(:,:), allocatable :: buf_re,buf_im
        real(r8), dimension(:,:), allocatable :: sm0,sm1,sm2
        real(r8), dimension(:), allocatable :: br,bi,bs !,delta,dwt
        real(r8) :: im_at_gamma,f0
        integer :: ie,ix,iy,l,imode,i,j
        !integer :: idelta

        allocate(buf_re(p%na*3+2,n_energy))
        allocate(buf_im(p%na*3+2,n_energy))
        buf_re=0.0_r8
        buf_im=0.0_r8
        allocate(br(n_energy))
        allocate(bi(n_energy))
        allocate(bs(n_energy))

        im_at_gamma = (igf%energy_axis(2) - igf%energy_axis(1))*0.25_r8

        ! allocate(delta(15))
        ! allocate(dwt(15))
        ! call lo_linspace(-im_at_gamma*4*2,im_at_gamma*4*2,delta)
        ! do ie=1,size(dwt)
        !     f0=(ie-1)/real(size(dwt)-1,r8)
        !     f0=abs(f0-0.5_r8)*2
        !     dwt(ie)=lo_gauss(f0,0.0_r8,0.5_r8)
        ! enddo

        allocate(buf_gr(nq,nq,p%na*3+2,n_energy))
        allocate(buf_gi(nq,nq,p%na*3+2,n_energy))
        allocate(buf_sr(nq,nq,p%na*3+2,n_energy))
        allocate(buf_si(nq,nq,p%na*3+2,n_energy))

        allocate(buf_om(nq,nq,p%na*3+2))
        allocate(buf_gp(nq,nq,p%na*3+2))
        allocate(buf_sp(nq,nq,p%na*3+2))
        buf_gr=0.0_r8
        buf_gi=0.0_r8
        buf_sr=0.0_r8
        buf_si=0.0_r8
        buf_om=0.0_r8
        buf_gp=0.0_r8
        buf_sp=0.0_r8
        gz=0.0_r8

        ! First we evaluate self-energy on the grid, as well as polariton frequencies
        l=0
        do ix=1,nq
            do iy=1,nq
                ! make it parallel
                l=l+1
                if ( mod(l,mw%n) .ne. mw%r ) cycle
                ! Get the polariton at this q
                qpoint%r = dx(ix)*plane%v1 + dx(iy)*plane%v2
                !call lo_get_small_group_of_qpoint(qpoint, p)
                call phonon%generate(fc, p, mem, qpoint)
                call photon%generate(p, fc, qpoint)
                call polariton%generate(phonon, photon, p, fc, mem, qpoint)

                do ie=1,n_energy
                    call evaluate_selfenergy_at_single_energy(igf,isoenergy(ie),polariton,buf_re(:,ie),buf_im(:,ie))
                enddo

                do ie=1,n_energy
                    buf_gr(ix,iy,:,ie)=buf_re(:,ie)
                    buf_gi(ix,iy,:,ie)=buf_im(:,ie)
                enddo
                buf_om(ix,iy,:)=polariton%omega
                buf_gp(ix,iy,:)=polariton%projection
            enddo
            if ( mw%talk ) write(*,*) ix,nq
        enddo
        call mw%allreduce('sum',buf_gi)
        call mw%allreduce('sum',buf_gr)
        call mw%allreduce('sum',buf_om)
        call mw%allreduce('sum',buf_gp)

        ! Next up we smear.
        allocate(sm0(1-nsmear:nq+nsmear,1-nsmear:nq+nsmear))
        allocate(sm2(1-nsmear:nq+nsmear,1-nsmear:nq+nsmear))
        allocate(sm1(-nsmear:nsmear,-nsmear:nsmear))
        sm0=0.0_r8
        sm1=0.0_r8
        do ix=-nsmear,nsmear
        do iy=-nsmear,nsmear
            f0=norm2(real([ix,iy],r8))
            f0=lo_gauss(f0,0.0_r8,1.5_r8)
            sm1(ix,iy)=f0
        enddo
        enddo

        l=0
        buf_sr=0.0_r8
        buf_si=0.0_r8
        do ie=1,n_energy
        do imode=1,p%na*3+2
            l=l+1
            if ( mod(l,mw%n) .ne. mw%r ) cycle
            sm0=0.0_r8
            sm2=0.0_r8
            sm0(1:nq,1:nq)=buf_gr(:,:,imode,ie)
            sm2(1:nq,1:nq)=buf_gi(:,:,imode,ie)
            do ix=1,nq
            do iy=1,nq
                do i=-nsmear,nsmear
                do j=-nsmear,nsmear
                    buf_sr(ix,iy,imode,ie)=buf_sr(ix,iy,imode,ie) + sm0(ix+i,iy+j)*sm1(i,j)
                    buf_si(ix,iy,imode,ie)=buf_si(ix,iy,imode,ie) + sm2(ix+i,iy+j)*sm1(i,j)
                enddo
                enddo
            enddo
            enddo
            if ( mw%talk ) write(*,*) 'smearing',l,n_energy*(p%na*3+2)
        enddo
        enddo

        l=0
        buf_sp=0.0_r8
        do imode=1,p%na*3+2
            l=l+1
            if ( mod(l,mw%n) .ne. mw%r ) cycle
            sm0=0.0_r8
            sm0(1:nq,1:nq)=buf_gp(:,:,imode)
            do ix=1,nq
            do iy=1,nq
                do i=-nsmear,nsmear
                do j=-nsmear,nsmear
                    buf_sp(ix,iy,imode)=buf_sp(ix,iy,imode) + sm0(ix+i,iy+j)*sm1(i,j)
                enddo
                enddo
            enddo
            enddo
            if ( mw%talk ) write(*,*) 'smearing',l,(p%na*3+2)
        enddo

        call mw%allreduce('sum',buf_si)
        call mw%allreduce('sum',buf_sr)
        call mw%allreduce('sum',buf_sp)

        gz=0.0_r8
        l=0
        do ix=1,nq
        do iy=1,nq
            ! make it parallel
            l=l+1
            if ( mod(l,mw%n) .ne. mw%r ) cycle

            do imode=1,p%na*3+2
                f0=buf_om(ix,iy,imode)
                if ( f0 .lt. lo_freqtol ) cycle
                bi=buf_si(ix,iy,imode,:)
                br=buf_sr(ix,iy,imode,:)
                bi=max(bi,im_at_gamma)
                call evaluate_spectral_function(isoenergy,bi,br,f0,bs)
                bs=bs*buf_sp(ix,iy,imode) !polariton%projection(imode)
                do ie=1,n_energy
                    gz(ix,iy,ie)=gz(ix,iy,ie) + bs(ie)
                enddo
            enddo
        enddo
        if ( mw%talk ) write(*,*) ix,nq
        enddo
        call mw%allreduce('sum',gz)

        ! Dump to hdf5?
        if ( mw%talk ) then
            call h5%init(__FILE__, __LINE__)
            call h5%open_file('write', 'outfile.hyperbolic.hdf5')

                call h5%store_data(plane%normal, h5%file_id, 'normal')
                call h5%store_data(plane%v1, h5%file_id, 'v1')
                call h5%store_data(plane%v2, h5%file_id, 'v2')
                call h5%store_data(dx, h5%file_id, 'dx')
                call h5%store_data(gz, h5%file_id, 'gz')

            call h5%close_file()
            call h5%destroy(__FILE__, __LINE__)
        endif

    end block interp

end subroutine

subroutine interpolate_to_path(dgf,p,pgf,bs,mw)
    !> self-energy at Gamma
    type(lo_polariton_gf), intent(in) :: dgf
    !> structure
    type(lo_crystalstructure), intent(in) :: p
    !> phonon self-energy
    type(lo_phonon_gf), intent(in) :: pgf
    !> bandstructure
    type(lo_polariton_bandstructure), intent(inout) :: bs
    !> mpi helper
    type(lo_mpi_helper), intent(inout) :: mw

    integer, parameter :: solrnk=0
    type(lo_polariton_selfenergy_interpolation) :: igf
    real(r8), dimension(:,:), allocatable :: buf_re,buf_im
    real(r8), dimension(:), allocatable :: buf_s
    real(r8) :: im_at_gamma

    integer :: ipt,imode

    ! Create the interpolation helper thingy?
    call generate_phonon_interpolation(igf,p,pgf,mw)

    ! Space on the head rank?
    if (mw%r .eq. solrnk) then
        allocate (bs%energy_axis( pgf%n_energy ))
        bs%energy_axis = pgf%energy_axis

        allocate(bs%spectral_function(pgf%n_energy,bs%n_point))
        allocate(bs%spectral_function_phonon(pgf%n_energy,bs%n_point))
        allocate(bs%spectral_function_photon(pgf%n_energy,bs%n_point))

        bs%spectral_function = 0.0_r8
        bs%spectral_function_phonon = 0.0_r8
        bs%spectral_function_photon = 0.0_r8
    end if

    allocate(buf_im(pgf%n_energy,bs%n_polariton_mode))
    allocate(buf_re(pgf%n_energy,bs%n_polariton_mode))
    allocate(buf_s(pgf%n_energy))
    buf_im=0.0_r8
    buf_re=0.0_r8
    buf_s=0.0_r8

    ! Start interpolating?
    do ipt=1,bs%n_point
        call evaluate_selfenergy(igf,bs%polariton(ipt),buf_re,buf_im,mw)

        if (mw%r .eq. solrnk) then

           ! put something at gamma to make the intensities not weird.
            im_at_gamma = (bs%energy_axis(2) - bs%energy_axis(1))*0.25_r8

            ! Evaluate spectral functions
            do imode = 1, bs%n_polariton_mode
                buf_s=0.0_r8
                if (bs%polariton(ipt)%omega(imode) .gt. lo_freqtol ) then
                    ! make sure we at least have some smearing?
                    buf_im(:,imode) = max(buf_im(:,imode), im_at_gamma)
                    call evaluate_spectral_function(bs%energy_axis, buf_im(:,imode), buf_re(:,imode), bs%polariton(ipt)%omega(imode), buf_s)
                    !bufs = bufs/lo_trapezoid_integration(buf_saxis, bufs)
                else
                    !do ie = 1, opts%nf
                    !   bufs(ie) = lo_lorentz(buf_saxis(ie), 0.0_r8, im_at_gamma)
                    !end do
                    !bufs = bufs/lo_trapezoid_integration(buf_saxis, bufs)
                end if
                bs%spectral_function(:,ipt) = bs%spectral_function(:,ipt) + buf_s
                bs%spectral_function_phonon(:,ipt) = bs%spectral_function_phonon(:,ipt) + buf_s * bs%polariton(ipt)%projection(imode)
                bs%spectral_function_photon(:,ipt) = bs%spectral_function_photon(:,ipt) + buf_s * max((1.0_r8-bs%polariton(ipt)%projection(imode)),0.0_r8)
            end do

            if ( mod(ipt,30) .eq. 0 ) then
                write(*,*) ipt,bs%n_point
            endif
        endif
    enddo

end subroutine

!> create interpolation object thingy
subroutine generate_phonon_interpolation(igf,p,pgf,mw)
    !> self-energy interpolator thing
    type(lo_polariton_selfenergy_interpolation), intent(inout) :: igf
    !> structure
    type(lo_crystalstructure), intent(in) :: p
    !> phonon self-energy at Gamma
    type(lo_phonon_gf), intent(in) :: pgf
    !> mpi helper
    type(lo_mpi_helper), intent(inout) :: mw

    complex(r8), dimension(:,:,:), allocatable :: op
    complex(r8), dimension(:,:), allocatable :: cm0,cm1,cm2,cm3
    complex(r8), dimension(:,:), allocatable :: trf_to_xyz
    real(r8) :: f0,f1
    integer :: i
    integer :: ie,imode,ix,iatom,ialpha

    ! dummy matrices for products
    allocate(cm0(pgf%n_mode,pgf%n_mode))
    allocate(cm1(pgf%n_mode,pgf%n_mode))
    allocate(cm2(pgf%n_mode,pgf%n_mode))
    allocate(cm3(pgf%n_mode,pgf%n_mode))
    cm0=0.0_r8
    cm1=0.0_r8
    cm2=0.0_r8
    cm3=0.0_r8

    ! Matrix that converts the phonon self-energy to mass-weighted xyz-space
    allocate(trf_to_xyz(pgf%n_mode,pgf%n_mode))
    trf_to_xyz=0.0_r8
    do i=1,pgf%n_mode
        f0=sqrt(pgf%phonon_frequency(i))
        do iatom=1,p%na
        do ix=1,3
            ialpha=(iatom-1)*3+ix
            f1=sqrt(p%mass(iatom)*2.0_r8)
            trf_to_xyz(ialpha,i)=pgf%phonon_eigenvector(ialpha,i)*f0*f1
        enddo
        enddo
    enddo

    ! We need all the spacegroup thingies to ensure we have the correct symmetry
    allocate(op(pgf%n_mode,pgf%n_mode,p%sym%n))
    do i=1,p%sym%n
        call lo_eigenvector_transformation_matrix(op(:,:,i),p%rcart,[0.0_r8,0.0_r8,0.0_r8],p%sym%op(i))
    enddo

    ! space for the xyz self-energy
    allocate(igf%sigma0(pgf%n_mode+3,pgf%n_mode+3,pgf%n_energy))
    igf%sigma0=0.0_r8

    ! baseline smearing for the photons to avoid divergence
    f0=(pgf%energy_axis(2)-pgf%energy_axis(1))*0.5_r8

    ! go over all energies?
    do ie=1,pgf%n_energy
        if ( mod(ie,mw%n) .ne. mw%r ) cycle
        ! phonon self-energy in mode-mode space
        cm0=0.0_r8
        do imode=1,pgf%n_mode
            cm0(imode,imode)=(pgf%im_3ph(ie,imode) + pgf%im_iso(ie,imode))*lo_imag + pgf%re_3ph(ie,imode)
        enddo
        ! convert to xyz
        call lo_gemm(trf_to_xyz,cm0,cm1)
        call lo_gemm(cm1,trf_to_xyz,cm0,transb='C')

        cm3=0.0_r8
        do i=1,p%sym%n
            call lo_gemm(op(:,:,i),cm0,cm1)
            call lo_gemm(cm1,op(:,:,i),cm2,transb='C')
            cm3=cm3+cm2
        enddo
        cm3=cm3/real(p%sym%n,r8)
        !cm3=lo_chop(cm3,1E-20_r8)

        igf%sigma0(1:pgf%n_mode,1:pgf%n_mode,ie)=cm3
        !igf%sigma0(1:pgf%n_mode,1:pgf%n_mode,ie)=cm0
        ! do i=pgf%n_mode+1,pgf%n_mode+3
        !     igf%sigma0(i,i,ie)=f0
        ! enddo
    enddo
    call mw%allreduce('sum',igf%sigma0)

    ! Maybe smooth them slightly in energy-space?
    deallocate(cm0)
    deallocate(cm1)
    deallocate(cm2)
    deallocate(cm3)
    deallocate(trf_to_xyz)

    ! And store the energy axis
    allocate(igf%energy_axis(pgf%n_energy))
    igf%energy_axis=pgf%energy_axis
end subroutine

!> evaluate self-energy at some q
subroutine evaluate_selfenergy(igf,wp,buf_re,buf_im,mw)
    !> interpolated self-energy
    type(lo_polariton_selfenergy_interpolation), intent(in) :: igf
    !> polariton
    type(lo_polariton_qpoint), intent(in) :: wp
    !> real self-energy
    real(r8), dimension(:,:), intent(inout) :: buf_re
    !> imaginary self-energy
    real(r8), dimension(:,:), intent(inout) :: buf_im
    !> mpi helper (optional)
    type(lo_mpi_helper), intent(inout), optional :: mw

    !complex(r8), dimension(:,:), allocatable :: trf
    complex(r8), dimension(:,:), allocatable :: cm0,cm1
    integer :: n_mode,n_energy
    integer :: imode,ie

    n_energy=size(igf%sigma0,3)
    n_mode=size(wp%omega)
    allocate(cm0(n_mode,n_mode+1))
    allocate(cm1(n_mode,n_mode))
    cm0=0.0_r8
    cm1=0.0_r8

    if ( present(mw) ) then
        buf_im=0.0_r8
        buf_re=0.0_r8
        do ie=1,n_energy
            if ( mod(ie,mw%n) .ne. mw%r ) cycle
            call lo_gemm(wp%theta,igf%sigma0(:,:,ie),cm0,transa='C')
            call lo_gemm(cm0,wp%theta,cm1)
            do imode=1,n_mode
                buf_re(ie,imode)=real(cm1(imode,imode),r8)
                buf_im(ie,imode)=aimag(cm1(imode,imode))
            enddo
        enddo
        call mw%allreduce('sum',buf_im)
        call mw%allreduce('sum',buf_re)
    else
        buf_im=0.0_r8
        buf_re=0.0_r8
        do ie=1,n_energy
            call lo_gemm(wp%theta,igf%sigma0(:,:,ie),cm0,transa='C')
            call lo_gemm(cm0,wp%theta,cm1)
            do imode=1,n_mode
                buf_re(ie,imode)=real(cm1(imode,imode),r8)
                buf_im(ie,imode)=aimag(cm1(imode,imode))
            enddo
        enddo
    endif

    deallocate(cm0)
    deallocate(cm1)
end subroutine

!> evaluate the self-energy at a certain energy
subroutine evaluate_selfenergy_at_single_energy(igf,eprobe,wp,buf_re,buf_im)
    !> interpolated self-energy
    type(lo_polariton_selfenergy_interpolation), intent(in) :: igf
    !> probing energy
    real(r8), intent(in) :: eprobe
    !> polariton
    type(lo_polariton_qpoint), intent(in) :: wp
    !> real self-energy
    real(r8), dimension(:), intent(inout) :: buf_re
    !> imaginary self-energy
    real(r8), dimension(:), intent(inout) :: buf_im

    complex(r8), dimension(:,:), allocatable :: cm0,cm1,cm2
    real(r8) :: f0
    integer :: n_mode,n_energy
    integer :: imode,ie

    n_mode=size(wp%omega)
    allocate(cm0(n_mode,n_mode+1))
    allocate(cm1(n_mode,n_mode))
    allocate(cm2(n_mode+1,n_mode+1))
    cm0=0.0_r8
    cm1=0.0_r8

    ! I'll make it simple by picking the closest energy?
    n_energy=size(igf%energy_axis)
    f0=real(n_energy,r8)*eprobe/igf%energy_axis(n_energy)
    ie=int(anint(f0))
    ie=max(ie,2)
    ie=min(ie,n_energy-1)

    buf_im=0.0_r8
    buf_re=0.0_r8

    cm2=igf%sigma0(:,:,ie-1)+igf%sigma0(:,:,ie)+igf%sigma0(:,:,ie+1)
    cm2=igf%sigma0(:,:,ie) !cm2/3.0_r8

    call lo_gemm(wp%theta,cm2,cm0,transa='C')
    call lo_gemm(cm0,wp%theta,cm1)
    do imode=1,n_mode
        buf_re(imode)=0.0_r8 !real(cm1(imode,imode),r8)
        buf_im(imode)=aimag(cm1(imode,imode))
    enddo

    deallocate(cm0)
    deallocate(cm1)
end subroutine

end module
