module lo_polariton_hyperbolic
!! Calculate self-energies on a 2D grid
use konstanter, only: r8, i8, lo_iou, lo_sqtol, lo_freqtol, lo_exitcode_param, lo_huge
use gottochblandat, only: walltime,lo_linear_interpolation,lo_looptimer,lo_progressbar,lo_progressbar_init,lo_linspace,open_file,lo_cross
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

use options, only: lo_opts
use polariton_selfenergy, only: lo_polariton_greensfunction
use lo_polariton_dispersion_relations, only: lo_set_polariton_scale,lo_polariton_dispersions,lo_polariton_qpoint,lo_photon_qpoint
use lineshape_helper, only: lo_spectralfunction_helper,evaluate_spectral_function
use lo_dielectric, only: lo_dielectric_response

implicit none
private
public :: create_polariton_hyperbolic_spectral_function

type lo_hyperbolic_sqe
    real(r8), dimension(3) :: q1=-lo_huge
    real(r8), dimension(3) :: q2=-lo_huge
end type

type lo_polariton_selfenergy_interpolation
end type

contains

!> Calculate the spectral function along a path in the BZ
subroutine create_polariton_hyperbolic_spectral_function(uc, fc, fct, fcf, di, qp, dr, pdr, opts, tmr, mw, mem)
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

    integer, parameter :: nq=30
    type(lo_hyperbolic_sqe) :: hp
    type(lo_polariton_greensfunction) :: gf
    type(lo_dielectric_response) :: dir
    type(lo_plane) :: plane

    real(r8), dimension(:), allocatable :: dx
    real(r8), parameter :: time_report_interval = 5.0_r8
    real(r8), dimension(:, :, :), allocatable :: buf_re, buf_im
    real(r8), dimension(:), allocatable :: buf_saxis
    real(r8) :: timer, t0, t1
    integer :: n_exact_pts_per_path, n_exact_pts, solrnk

    ! Start timers
    timer = walltime()
    t0 = timer
    t1 = timer

    ! Set some basic things
    init: block
        real(r8), dimension(3) :: v0,v1
        integer :: i,j,u

        if (mw%talk) then
            write (lo_iou, *) ''
            write (lo_iou, *) 'Calculating hyperbolic spectral function'
        end if

        ! How about we define a plane somehow?
        ! v0=[-1.0_r8,1.0_r8,0.0_r8]
        ! v1=[0.0_r8,0.0_r8,1.0_r8]
        ! v0=matmul(uc%reciprocal_latticevectors,v0)
        ! v1=matmul(uc%reciprocal_latticevectors,v1)
        ! v0=lo_cross(v0,v1)
        ! v1=0.0_r8

        v0=[0.0001_r8,1.0_r8,0.0002_r8]
        v0=matmul(uc%reciprocal_latticevectors,v0)
        v1=0.0_r8

        call plane%generate(point=v1,normal=v0)

        ! So the normal is in [0 1 0]-direction in reciprocal space
        if (mw%talk) then
            write(*,*) 'Definition of surface, Cartesian'
            write (lo_iou, *) 'normal:',plane%normal
            write (lo_iou, *) '    v1:',plane%v1
            write (lo_iou, *) '    v2:',plane%v2
            write(*,*) 'Definition of surface, fractional'
            write (lo_iou, *) 'normal:',matmul(uc%inv_reciprocal_latticevectors,plane%normal)
            write (lo_iou, *) '    v1:',matmul(uc%inv_reciprocal_latticevectors,plane%v1)
            write (lo_iou, *) '    v2:',matmul(uc%inv_reciprocal_latticevectors,plane%v2)
        end if

        ! Which rank do we solve serial things on?
        solrnk = 0

        ! Finally, we should initialize the self-energy calculator thingy!
        call gf%init(uc,opts,opts%verbosity+1)

        ! Pre-calculate the q-independent self-energy
        call gf%qindependent_selfenergy(qp, pdr, uc, fc, fct, di, tmr, mw, mem, opts%verbosity)

        allocate(dx(nq))
        call lo_linspace(-1.0_r8,1.0_r8,dx)
        ! Scale the distance somehow?
        dx=dx*fc%loto%polariton_qmax*1.0_r8

        ! Print actual q-vectors?
        if ( mw%r .eq. solrnk ) then
            u=open_file('out','dum_hyperbolic_qvec')
            do i=1,nq
            do j=1,nq
                v0=dx(i)*plane%v1 + dx(j)*plane%v2
                write(u,*) i,j,v0
            enddo
            enddo
            close(u)
        endif


    end block init

    ! Get the self-energies
    selfenergy: block
        real(r8), dimension(:), allocatable :: yim,yre,ysf,y0,y1
        type(lo_qpoint) :: qpoint
        type(lo_phonon_dispersions_qpoint) :: phonon
        type(lo_photon_qpoint) :: photon
        type(lo_polariton_qpoint) :: polariton

        integer :: i1,i2,imode,u,i


        allocate(yim(gf%n_energy))
        allocate(yre(gf%n_energy))
        allocate(ysf(gf%n_energy))
        allocate(y0(gf%n_energy))
        allocate(y1(gf%n_energy))
        yim=0.0_r8
        yre=0.0_r8
        ysf=0.0_r8
        y0=0.0_r8
        y1=0.0_r8

        if ( mw%r .eq. solrnk ) then
            u=open_file('out','dum_hyperbolic')
        endif
        do i1=1,nq
        do i2=1,nq
            if ( mw%talk ) write(*,*) 'gen',i1,i2

            !qpoint%r = dx(i1)*hp%q1 + dx(i2)*hp%q2
            qpoint%r = dx(i1)*plane%v1 + dx(i2)*plane%v2
            !v0=dx(i)*plane%v1 + dx(j)*plane%v2
            !qpoint%r = matmul(uc%reciprocal_latticevectors,qpoint%r)
            call lo_get_small_group_of_qpoint(qpoint, uc)

            call phonon%generate(fc, uc, mem, qpoint) !, qdirection=qin)
            call photon%generate(uc, fc, qpoint)
            call polariton%generate(phonon, photon, uc, fc, mem, qpoint) !, qdirection=qin)

            ! Actual operation:
            call gf%generate(qpoint, polariton, &
                uc, fc, fct, fcf, qp, dr, pdr, &
                tmr, mw, mem, -1)

            if ( mw%r .eq. solrnk ) then
                y0=0.0_r8
                y1=0.0_r8
                do imode=1,gf%n_mode
                    yim=gf%im_3ph(:,imode)
                    yre=gf%re_3ph(:,imode)
                    call evaluate_spectral_function(gf%energy_axis, yim, yre, polariton%omega(imode), ysf)
                    y0=y0 + polariton%projection(imode)*ysf
                    y1=y1 + (1.0_r8-polariton%projection(imode))*ysf
                enddo
                do i=1,gf%n_energy
                    write(u,*) y0(i) !,y1(i)
                enddo
            endif

        enddo
        enddo

        if ( mw%r .eq. solrnk ) then
            close(u)
        endif


    end block selfenergy

    ! ! Sensible place to start is to fix the values at small q, they
    ! ! can look weird otherwise. This is fast, so I do it serially.
    ! if (mw%r .eq. solrnk) then

    !     ! Now, interpolate the self-energy to all the points. Still only on the head rank.
    !     if ( bs%stride .gt. 1 ) then
    !     interpolate: block
    !         real(r8), dimension(:, :, :), allocatable :: bufr, bufi
    !         real(r8), dimension(:), allocatable :: xi
    !         real(r8) :: x
    !         integer :: imode, ipath, ie, ipt, jpt, i

    !         t0 = walltime()
    !         call mem%allocate(bufr, [n_exact_pts_per_path, gf%n_energy, gf%n_mode], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !         call mem%allocate(bufi, [n_exact_pts_per_path, gf%n_energy, gf%n_mode], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !         call mem%allocate(xi,n_exact_pts_per_path, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !         bufr = 0.0_r8
    !         bufi = 0.0_r8
    !         xi=0.0_r8

    !         call lo_progressbar_init()
    !         do ipath = 1, bs%n_path
    !             ! fetch the rough x-axis
    !             do i=1,n_exact_pts_per_path
    !                 xi(i)=bs%q_axis( bs%stride_q_ind(i,ipath) )
    !             enddo

    !             ! prefetch a buffer?
    !             bufr = 0.0_r8
    !             bufi = 0.0_r8
    !             do ipt = 1, n_exact_pts_per_path
    !                 jpt = (ipath - 1)*n_exact_pts_per_path + ipt
    !                 do imode = 1, gf%n_mode
    !                     bufr(ipt, :, imode) = buf_re(:, imode, jpt)
    !                     bufi(ipt, :, imode) = buf_im(:, imode, jpt)
    !                 end do
    !             end do
    !             ! Interpolate to the right place
    !             do ipt = 1, bs%n_point_per_path
    !                 jpt = (ipath - 1)*bs%n_point_per_path + ipt
    !                 x = bs%q_axis(jpt)
    !                 ! Interpolate the raw self-energies
    !                 do imode = 1, gf%n_mode
    !                 do ie = 1, gf%n_energy
    !                     bs%selfenergy_real(jpt, ie, imode) = lo_linear_interpolation(xi, bufr(:, ie, imode), x)
    !                     bs%selfenergy_imag(jpt, ie, imode) = lo_linear_interpolation(xi, bufi(:, ie, imode), x)
    !                 end do
    !                 end do

    !                 call lo_progressbar(' ... interpolating selfenergy', jpt, bs%n_point, walltime() - t0)
    !             end do
    !         end do
    !         call mem%deallocate(bufr, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !         call mem%deallocate(bufi, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !         call mem%deallocate(xi, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !     end block interpolate
    !     else
    !     nointerp: block
    !         integer :: ipt,imode,ie

    !         do ipt = 1, bs%n_point
    !         do imode = 1, bs%n_polariton_mode
    !             do ie = 1, opts%nf
    !                bs%selfenergy_imag(ipt,ie,imode)=buf_im(ie,imode,ipt)
    !                bs%selfenergy_real(ipt,ie,imode)=buf_re(ie,imode,ipt)
    !             enddo
    !         end do
    !         end do
    !     end block nointerp
    !     endif

    !     ! Kill some large arrays
    !     if ( allocated(buf_re       ) ) call mem%deallocate(buf_re        ,persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !     if ( allocated(buf_im       ) ) call mem%deallocate(buf_im        ,persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

    !     ! Now that I have the self-energies all over the place, makes sense to create the intensities
    !     spf: block
    !         real(r8), dimension(:), allocatable :: bufr, bufi, bufs
    !         real(r8) :: im_at_gamma, im_lower_limit
    !         integer :: ipt, imode

    !         ! put something at gamma to make the intensities not weird.
    !         im_at_gamma = (buf_saxis(2) - buf_saxis(1))*0.25_r8

    !         ! Also put a lower limit to the imaginary self-energy. This is to make
    !         ! the plot look sensible, nothing else. If a peak is sharper than the distance
    !         ! between two pixels, everything looks wonky.
    !         if (opts%minsmear .gt. 0) then
    !             im_lower_limit = (buf_saxis(2) - buf_saxis(1))*0.25_r8*opts%minsmear
    !         else
    !             im_lower_limit = (buf_saxis(2) - buf_saxis(1))*0.25_r8
    !         end if

    !         call mem%allocate(bufr, opts%nf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !         call mem%allocate(bufi, opts%nf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !         call mem%allocate(bufs, opts%nf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !         bufr = 0.0_r8
    !         bufi = 0.0_r8
    !         bufs = 0.0_r8

    !         allocate(bs%spectral_function(gf%n_energy,bs%n_point))
    !         allocate(bs%spectral_function_phonon(gf%n_energy,bs%n_point))
    !         allocate(bs%spectral_function_photon(gf%n_energy,bs%n_point))

    !         bs%spectral_function = 0.0_r8
    !         bs%spectral_function_phonon = 0.0_r8
    !         bs%spectral_function_photon = 0.0_r8
    !         do ipt = 1, bs%n_point

    !             ! Evaluate spectral functions
    !             do imode = 1, gf%n_mode
    !                 bufs=0.0_r8
    !                 if (bs%polariton(ipt)%omega(imode) .gt. lo_freqtol ) then
    !                     bufi = bs%selfenergy_imag(ipt, :, imode)
    !                     bufr = bs%selfenergy_real(ipt, :, imode)
    !                     ! make sure we at least have some smearing?
    !                     bufi = max(bufi, im_lower_limit)
    !                     call evaluate_spectral_function(buf_saxis, bufi, bufr, bs%polariton(ipt)%omega(imode), bufs)
    !                     !bufs = bufs/lo_trapezoid_integration(buf_saxis, bufs)
    !                 else
    !                     !do ie = 1, opts%nf
    !                     !   bufs(ie) = lo_lorentz(buf_saxis(ie), 0.0_r8, im_at_gamma)
    !                     !end do
    !                     !bufs = bufs/lo_trapezoid_integration(buf_saxis, bufs)
    !                 end if
    !                 bs%spectral_function(:,ipt) = bs%spectral_function(:,ipt) + bufs
    !                 bs%spectral_function_phonon(:,ipt) = bs%spectral_function_phonon(:,ipt) + bufs * bs%polariton(ipt)%projection(imode)
    !                 bs%spectral_function_photon(:,ipt) = bs%spectral_function_photon(:,ipt) + bufs * (1.0_r8-bs%polariton(ipt)%projection(imode))
    !             end do
    !         end do
    !         ! And store the energy axis
    !         bs%energy_axis = buf_saxis

    !         call mem%deallocate(bufr, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !         call mem%deallocate(bufi, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !         call mem%deallocate(bufs, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    !     end block spf

    ! endif ! mw%r .eq. solrnk

    ! ! And some cleanup
    ! if ( allocated(buf_re       ) ) call mem%deallocate(buf_re        ,persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    ! if ( allocated(buf_im       ) ) call mem%deallocate(buf_im        ,persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    ! if ( allocated(buf_saxis    ) ) call mem%deallocate(buf_saxis     ,persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
end subroutine

end module
