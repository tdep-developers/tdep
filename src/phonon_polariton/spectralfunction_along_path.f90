module spectralfunction_along_path
!! Calculate self-energies on a path
use konstanter, only: r8, i8, lo_iou, lo_sqtol, lo_freqtol, lo_exitcode_param
use gottochblandat, only: walltime,lo_linear_interpolation,lo_looptimer,lo_progressbar,lo_progressbar_init
use mpi_wrappers, only: lo_mpi_helper, lo_stop_gracefully
use lo_memtracker, only: lo_mem_helper
use lo_timetracker, only: lo_timer
use type_crystalstructure, only: lo_crystalstructure
use type_forceconstant_secondorder, only: lo_forceconstant_secondorder
use type_forceconstant_thirdorder, only: lo_forceconstant_thirdorder
use type_forceconstant_fourthorder, only: lo_forceconstant_fourthorder
use lo_dielectric_interaction, only: lo_dielectric_tensor
use type_qpointmesh, only: lo_qpoint_mesh
use type_phonon_dispersions, only: lo_phonon_dispersions
use lo_phonon_bandstructure_on_path, only: lo_phonon_bandstructure

use options, only: lo_opts
use polariton_selfenergy, only: lo_polariton_greensfunction
use lo_polariton_bandstructure_on_path, only: lo_polariton_bandstructure
use lo_polariton_dispersion_relations, only: lo_polariton_dispersions
use lineshape_helper, only: lo_spectralfunction_helper,evaluate_spectral_function
use lo_dielectric, only: lo_dielectric_response

implicit none

private
public :: create_polariton_spectral_function_along_path

contains

!> Calculate the spectral function along a path in the BZ
subroutine create_polariton_spectral_function_along_path(bs, uc, fc, fct, fcf, di, qp, isf, dr, pdr, opts, tmr, mw, mem)
    !> bandstructure
    type(lo_polariton_bandstructure), intent(inout) :: bs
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
    type(lo_dielectric_response) :: dir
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

        if (mw%talk) then
            write (lo_iou, *) ''
            write (lo_iou, *) 'Calculating spectral function along path'
        end if

        ! Which rank do we solve serial things on?
        solrnk = 0

        ! Figure out the number of 'real' points on each path, where the
        ! greensfunction is actually calculated:
        if ( bs%stride .gt. 1 ) then
            n_exact_pts_per_path=size(bs%stride_q_ind,1)
        else
            n_exact_pts_per_path=bs%n_point_per_path
        endif
        n_exact_pts=bs%n_path*n_exact_pts_per_path

        ! Make a little space for buffers
        if (mw%r .eq. solrnk) then
            call mem%allocate(buf_re, [opts%nf, pdr%n_mode, n_exact_pts], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%allocate(buf_im, [opts%nf, pdr%n_mode, n_exact_pts], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%allocate(buf_saxis, opts%nf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            buf_re = 0.0_r8
            buf_im = 0.0_r8
            buf_saxis = 0.0_r8
        end if

        ! On the head rank, and only there, do we make space
        ! for total self-energy.
        if (mw%r .eq. solrnk) then
            allocate (bs%energy_axis(opts%nf))
            !allocate (bs%spectral_function(bs%n_point, opts%nf))
            allocate (bs%selfenergy_real(bs%n_point, opts%nf, pdr%n_mode))
            allocate (bs%selfenergy_imag(bs%n_point, opts%nf, pdr%n_mode))
            bs%energy_axis = 0.0_r8
            !bs%spectral_function = 0.0_r8
            bs%selfenergy_real = 0.0_r8
            bs%selfenergy_imag = 0.0_r8

            allocate(bs%dielectric_tensor_imag(3,3,opts%nf,bs%n_point))
            allocate(bs%dielectric_tensor_real(3,3,opts%nf,bs%n_point))
            bs%dielectric_tensor_imag=0.0_r8
            bs%dielectric_tensor_real=0.0_r8
        end if

        call tmr%tock('prepare space')

        ! Finally, we should initialize the self-energy calculator thingy!
        call gf%init(uc,opts,opts%verbosity+1)

        ! And an additional summary regarding the path:
        if (mw%talk) then
            write (lo_iou, *) '              number of point:', bs%n_point, '(', n_exact_pts, ')'
            write (lo_iou, *) '              number of paths:', bs%n_path
            write (lo_iou, *) '       number points per path:', bs%n_point_per_path, '(', n_exact_pts_per_path, ')'
            write (lo_iou, *) '                       stride:', bs%stride
        end if

        ! Pre-calculate the q-independent self-energy
        call gf%qindependent_selfenergy(qp, pdr, uc, fc, fct, di, tmr, mw, mem, opts%verbosity)
        ! Calculate the self-energy at Gamma

        ! Pre-calculate polarization and polarizability matrix elements!
        call dir%initialize(di, uc, qp, pdr, fc, fct, gf%n_energy, opts%temperature, mw, mem, opts%verbosity)
    end block init

    ! Get the self-energies
    selfenergy: block
        real(r8), dimension(3) :: qdir
        real(r8) :: f0
        integer :: ipath, ipt, jpt, iqp, imode

        do ipath = 1, bs%n_path
        do ipt = 1, n_exact_pts_per_path
            ! Index among exact points
            jpt = (ipath - 1)*n_exact_pts_per_path + ipt
            ! Index to actual q-point
            if ( bs%stride .gt. 1 ) then
                iqp = bs%stride_q_ind(ipt,ipath)
            else
                iqp=jpt
            endif

            ! Generate the self-energy
            qdir = bs%segment(ipath)%r2 - bs%segment(ipath)%r1
            f0 = norm2(qdir)
            if (f0 .gt. lo_sqtol ) then
                qdir = qdir/f0
            else
                ! just pick something, I dunno. Or throw error?
                qdir = [1.0_r8, 0.0_r8, 0.0_r8]
            end if

            ! Actual operation:
            call gf%generate(bs%q(iqp), bs%polariton(iqp), &
                uc, fc, fct, fcf, qp, dr, pdr, &
                tmr, mw, mem, -1)

            if (mw%r .eq. solrnk) then
                ! Store self-energy in buffers
                buf_re(:, :, jpt) = gf%re_3ph + gf%re_4ph
                buf_im(:, :, jpt) = gf%im_3ph + gf%im_iso
                ! Store the shifts from third and fourth order while they are available
                ! do imode = 1, gf%n_mode
                !     buf_shift_3rd(imode, jpt) = gf%im_selfenergy_at_omega(imode)
                !     buf_shift_4th(imode, jpt) = gf%re_selfenergy_at_omega(imode)
                ! end do
                ! While we have the self-energy available it makes sense to
                ! stuff away the energy axis for the self-energy. First a sanity
                ! check!
                if (jpt .gt. 1) then
                    if (sum(abs(buf_saxis - gf%energy_axis))/opts%nf .gt. 1E-50_r8) then
                        call lo_stop_gracefully(['Inconsistent energy axis, should be impossible'], lo_exitcode_param, __FILE__, __LINE__, mw%comm)
                    end if
                end if
                buf_saxis = gf%energy_axis
            end if

            ! Generate the susceptibility and Raman response
            if ( bs%stride .le. 1 ) then
                call dir%generate(gf, bs%q(iqp), bs%polariton(iqp), di, uc, qp, pdr, fc, fct, isf, opts, tmr, mw, mem, verbosity = -1)

                if (mw%r .eq. solrnk) then
                    ! Store dielectric tensor
                    do imode=1,gf%n_mode
                        bs%dielectric_tensor_imag(:,:,:,iqp)=bs%dielectric_tensor_imag(:,:,:,iqp) + aimag( dir%chi_tensor_one(:,:,:,imode) )
                        bs%dielectric_tensor_real(:,:,:,iqp)=bs%dielectric_tensor_real(:,:,:,iqp) + real( dir%chi_tensor_one(:,:,:,imode) )
                    enddo
                end if
            endif

            if (mw%talk) then
                if (walltime() - t0 .gt. time_report_interval) then
                    call lo_looptimer('... spectralfunction along path', timer, walltime(), jpt, n_exact_pts)
                    t0 = walltime()
                end if
            end if

        end do
        end do
    end block selfenergy

    ! Sensible place to start is to fix the values at small q, they
    ! can look weird otherwise. This is fast, so I do it serially.
    if (mw%r .eq. solrnk) then

        ! fixsmallq: block
        !     real(r8), dimension(:), allocatable :: bufr, bufi
        !     real(r8), dimension(3) :: qv1, qv2
        !     real(r8) :: minomega, f0
        !     integer :: i_gamma, i_okpoint, ipt, jpt, iqp, ipath, imode
        !     logical :: beginning

        !     call mem%allocate(bufr, opts%nf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        !     call mem%allocate(bufi, opts%nf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        !     bufr = 0.0_r8
        !     bufi = 0.0_r8

        !     ! Smallest frequency that could have a proper selfenergy
        !     minomega = 10 !lo_freqtol !dr%omega_min*1E-7_r8

        !     t0 = walltime()
        !     call lo_progressbar_init()
        !     pathloop: do ipath = 1, bs%n_path
        !         ! Locate Gamma on this path
        !         qv1 = bs%segment(ipath)%r1 - uc%bz%gshift(bs%segment(ipath)%r1 + lo_degenvector)
        !         qv2 = bs%segment(ipath)%r2 - uc%bz%gshift(bs%segment(ipath)%r2 + lo_degenvector)
        !         ! does it contain gamma?
        !         if (norm2(qv1) .gt. lo_tol .and. norm2(qv2) .gt. lo_tol) cycle pathloop
        !         ! yup, contains Gamma, locate it.
        !         if (norm2(qv1) .lt. lo_tol) then
        !             i_gamma = 1
        !             beginning = .true.
        !         else
        !             i_gamma = n_pts_per_path
        !             beginning = .false.
        !         end if

        !         ! Now try to fix each band
        !         modeloop: do imode = 1, bs%n_polariton_mode
        !             ! Skip modes that don't need fixing, i.e. anything not acoustic.
        !             if (bs%polariton(i_gamma)%omega(imode) .gt. minomega) cycle modeloop
        !             ! Locate a neat point not gamma?
        !             i_okpoint = -1
        !             if (beginning) then
        !                 do ipt = 1, n_pts_per_path
        !                     iqp = buf_qind(ipt, ipath)
        !                     if (bs%polariton(iqp)%omega(imode) .gt. minomega) then
        !                         i_okpoint = ipt
        !                         exit
        !                     end if
        !                 end do
        !             else
        !                 do ipt = n_pts_per_path, 1, -1
        !                     iqp = buf_qind(ipt, ipath)
        !                     if (bs%polariton(iqp)%omega(imode) .gt. minomega) then
        !                         i_okpoint = ipt
        !                         exit
        !                     end if
        !                 end do
        !             end if
        !             if (i_okpoint .eq. -1) then
        !                 ! Keep self-energy at zero I guess
        !             else
        !                 ! Grab selfenergies for interpolation
        !                 jpt = (ipath - 1)*n_pts_per_path + i_okpoint
        !                 bufr = buf_re(:, imode, jpt)
        !                 bufi = buf_im(:, imode, jpt)
        !                 if (beginning) then
        !                     do ipt = i_gamma, i_okpoint
        !                         ! 0-1 scalar parameter for interpolation? makes sense perhaps.
        !                         f0 = lo_chop((ipt - i_gamma)/real(i_okpoint - i_gamma, r8), lo_sqtol)
        !                         jpt = (ipath - 1)*n_pts_per_path + ipt
        !                         buf_re(:, imode, jpt) = f0*bufr
        !                         buf_im(:, imode, jpt) = f0*bufi
        !                     end do
        !                 else
        !                     do ipt = i_okpoint, i_gamma
        !                         ! 0-1 scalar parameter for interpolation
        !                         f0 = lo_chop((ipt - i_gamma)/real(i_okpoint - i_gamma, r8), lo_sqtol)
        !                         jpt = (ipath - 1)*n_pts_per_path + ipt
        !                         buf_re(:, imode, jpt) = f0*bufr
        !                         buf_im(:, imode, jpt) = f0*bufi
        !                     end do
        !                 end if
        !             end if
        !         end do modeloop
        !         if (ipath .lt. bs%n_path) call lo_progressbar(' ... fixing tiny q', ipath, bs%n_path, walltime() - t0)
        !     end do pathloop
        !     call mem%deallocate(bufr, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        !     call mem%deallocate(bufi, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

        !     call lo_progressbar(' ... fixing tiny q', bs%n_path, bs%n_path, walltime() - t0)
        ! end block fixsmallq

        ! Now, interpolate the self-energy to all the points. Still only on the head rank.
        if ( bs%stride .gt. 1 ) then
        interpolate: block
            real(r8), dimension(:, :, :), allocatable :: bufr, bufi
            real(r8), dimension(:), allocatable :: xi
            real(r8) :: x
            integer :: imode, ipath, ie, ipt, jpt, i

            t0 = walltime()
            call mem%allocate(bufr, [n_exact_pts_per_path, gf%n_energy, gf%n_mode], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%allocate(bufi, [n_exact_pts_per_path, gf%n_energy, gf%n_mode], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%allocate(xi,n_exact_pts_per_path, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            bufr = 0.0_r8
            bufi = 0.0_r8
            xi=0.0_r8

            call lo_progressbar_init()
            do ipath = 1, bs%n_path
                ! fetch the rough x-axis
                do i=1,n_exact_pts_per_path
                    xi(i)=bs%q_axis( bs%stride_q_ind(i,ipath) )
                enddo

                ! prefetch a buffer?
                bufr = 0.0_r8
                bufi = 0.0_r8
                do ipt = 1, n_exact_pts_per_path
                    jpt = (ipath - 1)*n_exact_pts_per_path + ipt
                    do imode = 1, gf%n_mode
                        bufr(ipt, :, imode) = buf_re(:, imode, jpt)
                        bufi(ipt, :, imode) = buf_im(:, imode, jpt)
                    end do
                end do
                ! Interpolate to the right place
                do ipt = 1, bs%n_point_per_path
                    jpt = (ipath - 1)*bs%n_point_per_path + ipt
                    x = bs%q_axis(jpt)
                    ! Interpolate the raw self-energies
                    do imode = 1, gf%n_mode
                    do ie = 1, gf%n_energy
                        bs%selfenergy_real(jpt, ie, imode) = lo_linear_interpolation(xi, bufr(:, ie, imode), x)
                        bs%selfenergy_imag(jpt, ie, imode) = lo_linear_interpolation(xi, bufi(:, ie, imode), x)
                    end do
                    end do

                    call lo_progressbar(' ... interpolating selfenergy', jpt, bs%n_point, walltime() - t0)
                end do
            end do
            call mem%deallocate(bufr, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%deallocate(bufi, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%deallocate(xi, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        end block interpolate
        else
        nointerp: block
            integer :: ipt,imode,ie

            do ipt = 1, bs%n_point
            do imode = 1, bs%n_polariton_mode
                do ie = 1, opts%nf
                   bs%selfenergy_imag(ipt,ie,imode)=buf_im(ie,imode,ipt)
                   bs%selfenergy_real(ipt,ie,imode)=buf_re(ie,imode,ipt)
                enddo
            end do
            end do
        end block nointerp
        endif

        ! Kill some large arrays
        if ( allocated(buf_re       ) ) call mem%deallocate(buf_re        ,persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        if ( allocated(buf_im       ) ) call mem%deallocate(buf_im        ,persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

        ! Now that I have the self-energies all over the place, makes sense to create the intensities
        spf: block
            real(r8), dimension(:), allocatable :: bufr, bufi, bufs
            real(r8) :: im_at_gamma, im_lower_limit
            integer :: ipt, imode

            ! put something at gamma to make the intensities not weird.
            im_at_gamma = (buf_saxis(2) - buf_saxis(1))*0.25_r8

            ! Also put a lower limit to the imaginary self-energy. This is to make
            ! the plot look sensible, nothing else. If a peak is sharper than the distance
            ! between two pixels, everything looks wonky.
            if (opts%minsmear .gt. 0) then
                im_lower_limit = (buf_saxis(2) - buf_saxis(1))*0.25_r8*opts%minsmear
            else
                im_lower_limit = (buf_saxis(2) - buf_saxis(1))*0.25_r8
            end if

            call mem%allocate(bufr, opts%nf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%allocate(bufi, opts%nf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%allocate(bufs, opts%nf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            bufr = 0.0_r8
            bufi = 0.0_r8
            bufs = 0.0_r8

            allocate(bs%spectral_function(gf%n_energy,bs%n_point))
            allocate(bs%spectral_function_phonon(gf%n_energy,bs%n_point))
            allocate(bs%spectral_function_photon(gf%n_energy,bs%n_point))

            bs%spectral_function = 0.0_r8
            bs%spectral_function_phonon = 0.0_r8
            bs%spectral_function_photon = 0.0_r8
            do ipt = 1, bs%n_point

                ! Evaluate spectral functions
                do imode = 1, gf%n_mode
                    bufs=0.0_r8
                    if (bs%polariton(ipt)%omega(imode) .gt. lo_freqtol ) then
                        bufi = bs%selfenergy_imag(ipt, :, imode)
                        bufr = bs%selfenergy_real(ipt, :, imode)
                        ! make sure we at least have some smearing?
                        bufi = max(bufi, im_lower_limit)
                        call evaluate_spectral_function(buf_saxis, bufi, bufr, bs%polariton(ipt)%omega(imode), bufs)
                        !bufs = bufs/lo_trapezoid_integration(buf_saxis, bufs)
                    else
                        !do ie = 1, opts%nf
                        !   bufs(ie) = lo_lorentz(buf_saxis(ie), 0.0_r8, im_at_gamma)
                        !end do
                        !bufs = bufs/lo_trapezoid_integration(buf_saxis, bufs)
                    end if
                    bs%spectral_function(:,ipt) = bs%spectral_function(:,ipt) + bufs
                    bs%spectral_function_phonon(:,ipt) = bs%spectral_function_phonon(:,ipt) + bufs * bs%polariton(ipt)%projection(imode)
                    bs%spectral_function_photon(:,ipt) = bs%spectral_function_photon(:,ipt) + bufs * (1.0_r8-bs%polariton(ipt)%projection(imode))
                end do
            end do
            ! And store the energy axis
            bs%energy_axis = buf_saxis

            call mem%deallocate(bufr, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%deallocate(bufi, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%deallocate(bufs, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        end block spf

    endif ! mw%r .eq. solrnk

    ! And some cleanup
    if ( allocated(buf_re       ) ) call mem%deallocate(buf_re        ,persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    if ( allocated(buf_im       ) ) call mem%deallocate(buf_im        ,persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    if ( allocated(buf_saxis    ) ) call mem%deallocate(buf_saxis     ,persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
end subroutine

end module
