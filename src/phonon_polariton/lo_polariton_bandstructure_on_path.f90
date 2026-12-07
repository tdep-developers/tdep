module lo_polariton_bandstructure_on_path
use konstanter, only: r8, i8, lo_iou, lo_huge, lo_hugeint, lo_gnuplotterminal, lo_tol, lo_sqtol, lo_freqtol, &
                        lo_frequency_hartree_to_icm, lo_frequency_hartree_to_meV, lo_frequency_hartree_to_thz, &
                        lo_groupvel_hartreebohr_to_ms, lo_exitcode_param, lo_frequency_Hartree_to_Hz, lo_bohr_to_A, &
                        lo_exitcode_symmetry, lo_gitbranch, lo_gitrevision
use gottochblandat, only: open_file, walltime, lo_chop, tochar, lo_trueNtimes, lo_progressbar_init, lo_progressbar
use mpi_wrappers, only: lo_mpi_helper, lo_stop_gracefully
use lo_memtracker, only: lo_mem_helper
use hdf5_wrappers, only: lo_hdf5_helper
use type_crystalstructure, only: lo_crystalstructure
use type_phonon_dispersions, only: lo_phonon_dispersions_qpoint
use type_forceconstant_secondorder, only: lo_forceconstant_secondorder
use type_forceconstant_thirdorder, only: lo_forceconstant_thirdorder
use type_qpointmesh, only: lo_bandstructure
use lo_polariton_dispersion_relations, only: lo_photon_qpoint,lo_polariton_qpoint

implicit none
private
public :: lo_polariton_bandstructure

!> Phonon dispersions along a path in the Brillouin zone
type, extends(lo_bandstructure) :: lo_polariton_bandstructure
    !> number of phonon modes
    integer :: n_phonon_mode = -lo_hugeint
    !> number of photon modes
    integer :: n_photon_mode = -lo_hugeint
    !> number of polatiron modes
    integer :: n_polariton_mode = -lo_hugeint

    !> bare photon dispersions
    type(lo_photon_qpoint), dimension(:), allocatable :: photon
    !> bare phonon dispersions
    type(lo_phonon_dispersions_qpoint), dimension(:), allocatable :: phonon
    !> polariton dispersions
    type(lo_polariton_qpoint), dimension(:), allocatable :: polariton

    !> energy axis for spectral function
    real(r8), dimension(:), allocatable :: energy_axis
    !> spectral function (q,energy)
    real(r8), dimension(:, :), allocatable :: spectral_function
    !> spectral function (q,energy)
    real(r8), dimension(:, :), allocatable :: spectral_function_phonon
    real(r8), dimension(:, :), allocatable :: spectral_function_photon

    !> dielectric tensor (3x3xenergyxq)?
    real(r8), dimension(:,:,:,:), allocatable :: dielectric_tensor_real
    real(r8), dimension(:,:,:,:), allocatable :: dielectric_tensor_imag

    !> real part of the self-energy (q,energy,mode)
    real(r8), dimension(:, :, :), allocatable :: selfenergy_real
    !> imaginary part of the self-energy (q,energy,mode)
    real(r8), dimension(:, :, :), allocatable :: selfenergy_imag
contains
    !> calculate the bandstructure
    procedure :: generate
    !> write files to hdf5
    procedure :: write_to_hdf5
    !> write spectral_function to hdf5
    procedure :: write_spectral_function_to_hdf5
    ! !> size in memory, in bytes
    ! procedure :: size_in_mem => bs_size_in_mem
    ! !> destroy
    ! procedure :: destroy
end type

contains

!> Get the polariton dispersions along a path
subroutine generate(bs, p, fc, timereversal, mw, mem, verbosity, npts, fct, readpathfromfile, stride)
    !> bandstructure
    class(lo_polariton_bandstructure), intent(out) :: bs
    !> crystal structure
    type(lo_crystalstructure), intent(inout) :: p
    !> forceconstant
    type(lo_forceconstant_secondorder), intent(inout) :: fc
    !> Enforce time-reversal symmetry?
    logical, intent(in) :: timereversal
    !> MPI helper
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem
    !> how much to talk
    integer, intent(in) :: verbosity
    !> How many points between each high symmetry point?
    integer, intent(in), optional :: npts
    !> thirdorder forceconstant
    type(lo_forceconstant_thirdorder), intent(in), optional :: fct
    !> should the path be read from file?
    logical, intent(in), optional :: readpathfromfile
    !> are we going to use a stride at a later point?
    integer, intent(in), optional :: stride

    real(r8) :: timer
    logical :: readpath

    ! Start timer
    timer = walltime()

    ! ! set all the options, fetch the path and so on.
    initandheuristics: block
        integer :: i

        if (verbosity .gt. 0) then
            write (lo_iou, *) ''
            write (lo_iou, *) 'Calculating polariton dispersions on a q-point path'
        end if

        ! Make sure all the symmetry stuff is there!
        if (p%info%havewedge .eqv. .false.) then
            call p%classify('wedge', timereversal=timereversal)
        end if
        if (p%info%decidedtimereversal .eqv. .false.) then
            call lo_stop_gracefully(['time-reversal symmetry needs to be decided for dispersions on a path'], &
                                    lo_exitcode_param, __FILE__, __LINE__, mw%comm)
        end if
        if (p%sym%timereversal .neqv. timereversal) then
            call lo_stop_gracefully(['Conflicting instructions regarding time-reversal symmetry for dispersions on path'], &
                                    lo_exitcode_param, __FILE__, __LINE__, mw%comm)
        end if

        ! read or generate path
        if (present(readpathfromfile)) then
            readpath = readpathfromfile
        else
            readpath = .false.
        end if
        ! Number of points
        if (present(npts)) then
            bs%n_point_per_path = npts
        else
            bs%n_point_per_path = 100
        end if
        ! Use a stride at some point
        if ( present(stride) ) then
            bs%stride=stride
        else
            bs%stride=-1
        endif
        ! Coordinates of the path
        if (readpath) then
            call bs%read_path_from_file(p, mw, verbosity)
        else
            call bs%standardpath(p, mw, verbosity)
        end if

        ! Start making some space. First the bare photons.
        bs%n_photon_mode=2
        allocate(bs%photon(bs%n_point))
        do i=1,bs%n_point
            bs%photon(i)%omega=0.0_r8
            bs%photon(i)%egv=0.0_r8
        enddo

        ! Then bare phonons
        bs%n_phonon_mode=p%na*3
        allocate (bs%phonon(bs%n_point))
        do i = 1, bs%n_point
            allocate (bs%phonon(i)%omega(bs%n_phonon_mode))
            allocate (bs%phonon(i)%egv(bs%n_phonon_mode, bs%n_phonon_mode))
            allocate (bs%phonon(i)%vel(3, bs%n_phonon_mode))
            allocate (bs%phonon(i)%degeneracy(bs%n_phonon_mode))
            allocate (bs%phonon(i)%degenmode(bs%n_phonon_mode, bs%n_phonon_mode))

            bs%phonon(i)%omega = 0.0_r8
            bs%phonon(i)%egv = 0.0_r8
            bs%phonon(i)%vel = 0.0_r8
            bs%phonon(i)%degeneracy = 0
            bs%phonon(i)%degenmode = 0
        end do

        ! Finally the polaritons
        bs%n_polariton_mode = p%na*3 + 2
        allocate(bs%polariton(bs%n_point))
        do i=1,bs%n_point
            allocate(bs%polariton(i)%omega(bs%n_polariton_mode))
            allocate(bs%polariton(i)%U(bs%n_polariton_mode,bs%n_polariton_mode))
            allocate(bs%polariton(i)%iU(bs%n_polariton_mode,bs%n_polariton_mode))
            allocate(bs%polariton(i)%theta(p%na*3+3,bs%n_polariton_mode))
            allocate(bs%polariton(i)%V(p%na*3+3,bs%n_polariton_mode))
            allocate(bs%polariton(i)%iV(p%na*3+3,bs%n_polariton_mode))
            allocate(bs%polariton(i)%vel(3,bs%n_polariton_mode))
            allocate(bs%polariton(i)%projection(bs%n_polariton_mode))
            bs%polariton(i)%omega=0.0_r8
            bs%polariton(i)%U=0.0_r8
            bs%polariton(i)%iU=0.0_r8
            bs%polariton(i)%theta=0.0_r8
            bs%polariton(i)%V=0.0_r8
            bs%polariton(i)%iV=0.0_r8
            bs%polariton(i)%vel=0.0_r8
            bs%polariton(i)%projection=0.0_r8
        enddo
    end block initandheuristics

    ! calculate the actual dispersions
    barephotonsphonons: block
        type(lo_polariton_qpoint) :: dummy_polariton
        type(lo_photon_qpoint) :: dummy_photon
        complex(r8), dimension(:,:,:), allocatable :: buf_egv
        real(r8), dimension(:,:,:), allocatable :: buf_vel
        real(r8), dimension(:,:), allocatable :: buf_omega
        real(r8), dimension(3) :: qdir
        real(r8) :: f0
        integer :: iq,lq,nq,j

        call mem%allocate(buf_egv,[3,3,bs%n_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(buf_vel,[3,3,bs%n_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(buf_omega,[2,bs%n_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        buf_egv=0.0_r8
        buf_vel=0.0_r8
        buf_omega=0.0_r8

        ! Count q-points per rank for some reason
        nq=0
        do iq=1,bs%n_point
            if ( mod(iq,mw%n) .ne. mw%r ) cycle
            nq=nq+1
        enddo

        ! Generate in parallel
        if (verbosity .gt. 0) call lo_progressbar_init()
        lq=0
        do iq=1,bs%n_point
            if ( mod(iq,mw%n) .ne. mw%r ) cycle
            lq=lq+1

            ! get the direction for lo-to splitting
            j = bs%q(iq)%path
            qdir = bs%segment(j)%r2 - bs%segment(j)%r1
            f0 = norm2(qdir)
            if (f0 .gt. lo_sqtol) then
                qdir = qdir/f0
            else
                call lo_stop_gracefully(['Q-point path with no length, makes no sense.'], &
                    lo_exitcode_param, __FILE__, __LINE__, mw%comm)
            end if

            call dummy_photon%generate(p, fc, qpoint=bs%q(iq),qdirection=qdir)
            buf_egv(:,:,iq)=dummy_photon%egv
            buf_omega(:,iq)=dummy_photon%omega
            buf_vel(:,:,iq)=dummy_photon%vel

            if (verbosity .gt. 0) then
                if (lo_trueNtimes(lq, 127, nq)) call lo_progressbar(' ... bare photons', lq, nq, walltime() - timer)
            end if
        enddo
        call mw%allreduce('sum',buf_egv)
        call mw%allreduce('sum',buf_vel)
        call mw%allreduce('sum',buf_omega)

        do iq=1,bs%n_point
            bs%photon(iq)%omega=buf_omega(:,iq)
            bs%photon(iq)%egv=buf_egv(:,:,iq)
            bs%photon(iq)%vel=buf_vel(:,:,iq)
        enddo

        call mem%deallocate(buf_egv, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%deallocate(buf_vel, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%deallocate(buf_omega, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        if (verbosity .gt. 0) call lo_progressbar(' ... bare photons', nq, nq, walltime() - timer)

        ! Now we do bare phonons
        if (verbosity .gt. 0) call lo_progressbar_init()
        lq = 0
        do iq = 1, bs%n_point
            if (mod(iq, mw%n) .ne. mw%r) cycle
            lq = lq + 1

            ! get the direction for lo-to splitting
            j = bs%q(iq)%path
            qdir = bs%segment(j)%r2 - bs%segment(j)%r1
            f0 = norm2(qdir)
            if (f0 .gt. lo_sqtol) then
                qdir = qdir/f0
            else
                call lo_stop_gracefully(['Q-point path with no length, makes no sense.'], &
                    lo_exitcode_param, __FILE__, __LINE__, mw%comm)
            end if
            ! the actual dispersions
            call bs%phonon(iq)%generate(fc, p, mem, bs%q(iq), qdirection=qdir)
            ! and report?
            if (verbosity .gt. 0) then
                if (lo_trueNtimes(lq, 127, nq)) call lo_progressbar(' ... bare phonons', lq, nq, walltime() - timer)
            end if
        end do
        ! And communicate the bare phonons
        call allgather_phonon(bs,mw,mem)
        if (verbosity .gt. 0) call lo_progressbar(' ... bare_phonons', nq, nq, walltime() - timer)

        ! And now for the actual polaritons?
        if (verbosity .gt. 0) call lo_progressbar_init()

        lq = 0
        do iq = 1, bs%n_point
            if (mod(iq, mw%n) .ne. mw%r) cycle

            ! get the direction for lo-to splitting
            j = bs%q(iq)%path
            qdir = bs%segment(j)%r2 - bs%segment(j)%r1
            f0 = norm2(qdir)
            if (f0 .gt. lo_sqtol) then
                qdir = qdir/f0
            else
                call lo_stop_gracefully(['Q-point path with no length, makes no sense.'], &
                    lo_exitcode_param, __FILE__, __LINE__, mw%comm)
            end if

            ! the actual dispersions
            call bs%polariton(iq)%generate(&
                bs%phonon(iq),&
                bs%photon(iq), &
                p, fc, mem, qpoint=bs%q(iq), &
                qdirection = qdir)

            if (verbosity .gt. 0) then
                lq = lq + 1
                if (lo_trueNtimes(lq, 127, nq)) call lo_progressbar(' ... polaritons', lq, nq, walltime() - timer)
            end if
        end do

        ! Sync across ranks
        call allgather_polariton(bs, mw, mem)

        ! finish reporting
        if (verbosity .gt. 0) call lo_progressbar(' ... polaritons', nq, nq, walltime() - timer)
    end block barephotonsphonons

    if (verbosity .gt. 0) write (lo_iou, *) 'Calculated dispersion on path in ', tochar(walltime() - timer), 's'
end subroutine

!> Distribute a phonon dispersion object over MPI, all-to-all
subroutine allgather_phonon(bs, mw, mem)
    !> phonon dispersions
    class(lo_polariton_bandstructure), intent(inout) :: bs
    !> mpi helper
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem

    character, dimension(:), allocatable :: sbuf, rbuf
    integer :: i, j, ctr, ctr_tot, pos

    ! Start counting bytes per rank that should be sent.
    ctr = 0
    do i = 1, bs%n_point
        if (mod(i, mw%n) .ne. mw%r) cycle
        ! first want I pack the q-index
        ctr = ctr + storage_size(i)/8
        ! then the rest of the q-point
        ctr = ctr + bs%phonon(i)%size_packed()
    end do

    ! Get size per rank and offset
    call mw%size_and_offset(ctr, ctr_tot)

    ! Space for communication buffers
    if (ctr .gt. 0) then
        call mem%allocate(sbuf, ctr, persistent=.false., scalable=.true., file=__FILE__, line=__LINE__)
    else
        call mem%allocate(sbuf, 1, persistent=.false., scalable=.true., file=__FILE__, line=__LINE__)
    end if
    call mem%allocate(rbuf, ctr_tot, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

    ! Pack things into send buffer
    pos = 0
    do i = 1, bs%n_point
        if (mod(i, mw%n) .ne. mw%r) cycle
        ! pack the index
        call mw%pack(i, sbuf, pos)
        ! pack the point
        call bs%phonon(i)%pack_to_buf(sbuf, pos, mw)
    end do
    ! Now I can commence operation actual operation
    call mw%allgatherv(sbuf, rbuf, mw%ctr_size_per_rank, mw%ctr_offset_per_rank, __FILE__, __LINE__)
    ! Clear the send buffer
    call mem%deallocate(sbuf, persistent=.false., scalable=.true., file=__FILE__, line=__LINE__)
    ! Start unpacking
    pos = 0
    do j = 1, bs%n_point
        ! fetch which q-index is stored here
        call mw%unpack(i, rbuf, pos)
        ! unpack the point
        call bs%phonon(i)%unpack_from_buf(rbuf, pos, mw)
    end do
    ! Clear the recieve buffer
    call mem%deallocate(rbuf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
end subroutine

subroutine allgather_polariton(bs, mw, mem)
    !> phonon dispersions
    class(lo_polariton_bandstructure), intent(inout) :: bs
    !> mpi helper
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem

    character, dimension(:), allocatable :: sbuf, rbuf
    integer :: i, j, ctr, ctr_tot, pos

    ! Start counting bytes per rank that should be sent.
    ctr = 0
    do i = 1, bs%n_point
        if (mod(i, mw%n) .ne. mw%r) cycle
        ! first want I pack the q-index
        ctr = ctr + storage_size(i)/8
        ! then the rest of the q-point
        ctr = ctr + bs%polariton(i)%size_packed()
    end do

    ! Get size per rank and offset
    call mw%size_and_offset(ctr, ctr_tot)

    ! Space for communication buffers
    if (ctr .gt. 0) then
        call mem%allocate(sbuf, ctr, persistent=.false., scalable=.true., file=__FILE__, line=__LINE__)
    else
        call mem%allocate(sbuf, 1, persistent=.false., scalable=.true., file=__FILE__, line=__LINE__)
    end if
    call mem%allocate(rbuf, ctr_tot, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

    ! Pack things into send buffer
    pos = 0
    do i = 1, bs%n_point
        if (mod(i, mw%n) .ne. mw%r) cycle
        ! pack the index
        call mw%pack(i, sbuf, pos)
        ! pack the point
        call bs%polariton(i)%pack_to_buf(sbuf, pos, mw)
    end do
    ! Now I can commence operation actual operation
    call mw%allgatherv(sbuf, rbuf, mw%ctr_size_per_rank, mw%ctr_offset_per_rank, __FILE__, __LINE__)
    ! Clear the send buffer
    call mem%deallocate(sbuf, persistent=.false., scalable=.true., file=__FILE__, line=__LINE__)
    ! Start unpacking
    pos = 0
    do j = 1, bs%n_point
        ! fetch which q-index is stored here
        call mw%unpack(i, rbuf, pos)
        ! unpack the point
        call bs%polariton(i)%unpack_from_buf(rbuf, pos, mw)
    end do
    ! Clear the recieve buffer
    call mem%deallocate(rbuf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
end subroutine

!> dump a dispersion plot
subroutine write_to_hdf5(bs, uc, enhet, filename, mem, hdftag)
    !> the dispersion relations along the path
    class(lo_polariton_bandstructure), intent(in) :: bs
    !> crystal structure
    type(lo_crystalstructure), intent(in) :: uc
    !> unit
    character(len=3), intent(in) :: enhet
    !> filename
    character(len=*), intent(in) :: filename
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem
    !> optionally, write to an already open hdf5 file.
    integer(i8), intent(in), optional :: hdftag

    type(lo_hdf5_helper) :: h5
    character(len=10), dimension(:), allocatable :: dumlbl
    character(len=1000) :: lblstr, unitstr
    !complex(r8), dimension(3) :: cv0
    real(r8), dimension(:, :), allocatable :: d2
    real(r8), dimension(:, :, :), allocatable :: d3
    real(r8) :: unitfactor, f0,f1
    integer :: i, j, k

    select case (enhet)
    case ('thz')
        unitfactor = lo_frequency_hartree_to_THz
        unitstr = 'THz'
    case ('mev')
        unitfactor = lo_frequency_hartree_to_meV
        unitstr = 'meV'
    case ('icm')
        unitfactor = lo_frequency_hartree_to_icm
        unitstr = 'cm^-^1'
    case default
        call lo_stop_gracefully(['Unknown unit'], lo_exitcode_param, __FILE__, __LINE__)
    end select

    ! create the file, or use the provided tag
    if (present(hdftag)) then
        ! Write to the tag that was provided
        h5%file_id = hdftag
    else
        ! Create a new file.
        call h5%init(__FILE__, __LINE__)
        call h5%open_file('write', trim(filename))
    end if

    ! Dump some metadata
    call h5%open_group('write', 'metadata')
    call h5%store_attribute(lo_gitbranch, h5%group_id, 'git_branch')
    call h5%store_attribute(lo_gitrevision, h5%group_id, 'git_revision')
    call h5%close_group()

    ! Dump the scalar x-axis
    call h5%store_data(bs%q_axis/lo_bohr_to_A, h5%file_id, 'q_values', enhet='A^-1', dimensions='q-point')
    ! The ticks for the x-axis
    call h5%store_data(bs%q_axis_ticks/lo_bohr_to_A, h5%file_id, 'q_ticks', enhet='A^-1')
    ! The labels for the x-ticks, really annoying
    allocate (dumlbl(size(bs%q_axis_tick_labels, 1)))
    do i = 1, size(dumlbl, 1)
        k = 0
        dumlbl(i) = '         '
        do j = 1, len(dumlbl(i))
            if (bs%q_axis_tick_labels(i) (j:j) .ne. '|') then
                k = k + 1
                dumlbl(i) (k:k) = trim(bs%q_axis_tick_labels(i) (j:j))
            end if
        end do
        if (trim(dumlbl(i)) .eq. 'Γ') then
            dumlbl(i) = 'G'
        end if
    end do
    lblstr = ''
    do i = 1, size(dumlbl, 1)
        lblstr = trim(lblstr)//' '//trim(dumlbl(i))
    end do
    deallocate (dumlbl)
    call h5%store_attribute(trim(adjustl(lblstr)), h5%file_id, 'q_tick_labels')
    ! Actual q-vectors
    call mem%allocate(d2, [3, bs%n_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    d2=0.0_r8
    do i=1,bs%n_point
        d2(:,i)=bs%q(i)%r/lo_bohr_to_A
    enddo
    call h5%store_data(d2, h5%file_id, 'q_vectors', enhet=trim(unitstr), dimensions='q-point,mode')
    call mem%deallocate(d2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

    ! Dump phonon things
    if (allocated(bs%phonon(1)%omega)) then
        call mem%allocate(d2, [bs%n_phonon_mode, bs%n_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        d2 = 0.0_r8
        do i = 1, bs%n_point
            d2(:, i) = bs%phonon(i)%omega*unitfactor
        end do
        call h5%store_data(d2, h5%file_id, 'bare_phonon_frequencies', enhet=trim(unitstr), dimensions='q-point,mode')
        call mem%deallocate(d2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

        call mem%allocate(d3, [bs%n_phonon_mode, bs%n_phonon_mode, bs%n_point], &
                            persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        do i = 1, bs%n_point
            d3(:, :, i) = lo_chop(real(bs%phonon(i)%egv), lo_sqtol)
        end do
        call h5%store_data(d3, h5%file_id, 'phonon_eigenvectors_re', enhet='dimensionless', dimensions='q-point,mode,atomxyz')
        do i = 1, bs%n_point
            d3(:, :, i) = lo_chop(aimag(bs%phonon(i)%egv), lo_sqtol)
        end do
        call h5%store_data(d3, h5%file_id, 'phonon_eigenvectors_im', enhet='dimensionless', dimensions='q-point,mode,atomxyz')
        call mem%deallocate(d3, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    end if

    ! Dump photon things
    if ( allocated(bs%photon) ) then
        call mem%allocate(d2, [bs%n_photon_mode, bs%n_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        d2 = 0.0_r8
        do i = 1, bs%n_point
            d2(:, i) = bs%photon(i)%omega*unitfactor
        end do
        call h5%store_data(d2, h5%file_id, 'bare_photon_frequencies', enhet=trim(unitstr), dimensions='q-point,mode')
        call mem%deallocate(d2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

        call mem%allocate(d3, [3,bs%n_photon_mode, bs%n_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        d3 = 0.0_r8
        do i = 1, bs%n_point
            d3(:,:,i) = bs%photon(i)%vel(:,1:bs%n_photon_mode)*unitfactor*lo_bohr_to_A
            !write(*,*) 'i',i,norm2(d3(:,1,i))
        end do
        call h5%store_data(d3, h5%file_id, 'bare_photon_group_velocities', enhet=trim(unitstr), dimensions='q-point,mode,xyz')
        call mem%deallocate(d3, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    endif

    ! Dump polariton things?
    call mem%allocate(d2, [size(bs%polariton(1)%omega), bs%n_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    d2 = 0.0_r8
    do i = 1, bs%n_point
        d2(:, i) = bs%polariton(i)%omega*unitfactor
    end do
    call h5%store_data(d2, h5%file_id, 'polariton_frequencies', enhet=trim(unitstr), dimensions='q-point,mode')
    call mem%deallocate(d2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

    ! Dump polariton eigenvectors
    call mem%allocate(d3, [uc%na*3+3,bs%n_polariton_mode, bs%n_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    d3=0.0_r8
    do i = 1, bs%n_point
        do j=1, bs%n_polariton_mode
            d3(:,j,i) = real(bs%polariton(i)%theta(:,j),r8)
        enddo
    enddo
    call h5%store_data(d3, h5%file_id, 'polariton_eigenvector_re', enhet=trim(unitstr), dimensions='q-point,mode,xyz')
    d3=0.0_r8
    do i = 1, bs%n_point
        do j=1, bs%n_polariton_mode
            d3(:,j,i) = aimag(bs%polariton(i)%theta(:,j))
        enddo
    enddo
    call h5%store_data(d3, h5%file_id, 'polariton_eigenvector_im', enhet=trim(unitstr), dimensions='q-point,mode,xyz')

    call mem%deallocate(d3, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

    ! Dump group velocities
    call mem%allocate(d3, [3,bs%n_polariton_mode, bs%n_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    d3=0.0_r8
    do i = 1, bs%n_point
        d3(:,:,i) = bs%polariton(i)%vel*unitfactor*lo_bohr_to_A
    enddo
    call h5%store_data(d3, h5%file_id, 'polariton_group_velocities', enhet=trim(unitstr), dimensions='q-point,mode,xyz')
    call mem%deallocate(d3, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

    ! Project as phonon or photon-like?
    call mem%allocate(d2, [size(bs%polariton(1)%omega), bs%n_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    d2=0.0_r8
    do i = 1, bs%n_point
    do j = 1, uc%na*3+2
        d2(j,i)=bs%polariton(i)%projection(j)
    enddo
    enddo
    call h5%store_data(d2, h5%file_id, 'projection_onto_phonon', enhet=trim(unitstr), dimensions='q-point,mode')
    call mem%deallocate(d2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

    ! close the file and hdf5, if relevant.
    if (present(hdftag) .eqv. .false.) then
        call h5%close_file()
        call h5%destroy(__FILE__, __LINE__)
    end if
end subroutine

!> write lineshapes along a path as an hdf5 file
subroutine write_spectral_function_to_hdf5(bs, enhet, filename)
    !> bandstructure and other things
    class(lo_polariton_bandstructure), intent(inout) :: bs
    !> the frequency unit
    character(len=3), intent(in) :: enhet
    !> the filename
    character(len=*), intent(in) :: filename

    type(lo_hdf5_helper) :: h5
    real(r8) :: unitfactor
    integer :: i, j, k
    character(len=30), dimension(:), allocatable :: dumlbl
    character(len=2000) :: lblstr, unitstr

    ! Fix the unit?
    select case (enhet)
    case ('thz')
        unitfactor = lo_frequency_Hartree_to_THz
        unitstr = 'Thz'
    case ('icm')
        unitfactor = lo_frequency_Hartree_to_icm
        unitstr = '1/cm'
    case ('mev')
        unitfactor = lo_frequency_Hartree_to_meV
        unitstr = 'meV'
    case default
        call lo_stop_gracefully(["Unknown unit, try 'thz', 'mev' or 'icm'"], lo_exitcode_param, __FILE__, __LINE__)
    end select

    ! Create a new file.
    call h5%init(__FILE__, __LINE__)
    call h5%open_file('write', trim(filename))

    ! the x-axis ticks
    call h5%store_data(bs%q_axis_ticks/lo_bohr_to_A, h5%file_id, 'q_ticks', enhet='1/A')
    ! and the tick labels, horribly annoying.
    allocate (dumlbl(size(bs%q_axis_tick_labels, 1)))
    do i = 1, size(dumlbl)
        k = 0
        dumlbl(i) = '         '
        do j = 1, len(dumlbl(i))
            if (bs%q_axis_tick_labels(i) (j:j) .ne. '|') then
                k = k + 1
                dumlbl(i) (k:k) = trim(bs%q_axis_tick_labels(i) (j:j))
            end if
        end do
        if (trim(dumlbl(i)) .eq. 'Γ') then
            dumlbl(i) = 'G'
        end if
    end do
    lblstr = ''
    do i = 1, size(dumlbl, 1)
        lblstr = trim(lblstr)//' '//trim(dumlbl(i))
    end do
    ! simple stuff
    call h5%store_attribute(trim(adjustl(lblstr)), h5%file_id, 'q_tick_labels')
    call h5%store_data(bs%q_axis/lo_bohr_to_A, h5%file_id, 'q_values', enhet='dimensionless')
    call h5%store_data(bs%energy_axis*unitfactor, h5%file_id, 'energy_values', enhet=trim(unitstr))
    call h5%store_attribute(trim(unitstr), h5%file_id, 'energy_unit')
    ! Store the actual spectralfunction and selfenergy. The unit conversion is a little
    ! annoying, these arrays can be huge, so I don't want to allocate them again. I just
    ! scale them, and then unscale after writing.
    bs%spectral_function = bs%spectral_function/unitfactor
    call h5%store_data(bs%spectral_function, h5%file_id, 'spectral_function', enhet='1/'//trim(unitstr), dimensions='energy,q')
    bs%spectral_function = bs%spectral_function*unitfactor

    bs%spectral_function_phonon = bs%spectral_function_phonon/unitfactor
    call h5%store_data(bs%spectral_function_phonon, h5%file_id, 'spectral_function_phonon', enhet='1/'//trim(unitstr), dimensions='energy,q')
    bs%spectral_function_phonon = bs%spectral_function_phonon*unitfactor

    bs%spectral_function_photon = bs%spectral_function_photon/unitfactor
    call h5%store_data(bs%spectral_function_photon, h5%file_id, 'spectral_function_photon', enhet='1/'//trim(unitstr), dimensions='energy,q')
    bs%spectral_function_photon = bs%spectral_function_photon*unitfactor


    ! if (allocated(bs%spectral_function_with_prefactor)) then
    !     bs%spectral_function_with_prefactor = bs%spectral_function_with_prefactor/unitfactor
    !     call h5%store_data(bs%spectral_function_with_prefactor, h5%file_id, &
    !                         'spectral_function_with_prefactor', enhet='dimensionless', dimensions='energy,q')
    !     bs%spectral_function_with_prefactor = bs%spectral_function_with_prefactor*unitfactor
    ! end if

    if (allocated(bs%selfenergy_real)) then
        bs%selfenergy_real = bs%selfenergy_real*unitfactor
        bs%selfenergy_imag = bs%selfenergy_imag*unitfactor
        call h5%store_data(bs%selfenergy_real, h5%file_id, &
                            'real_self_energy', enhet=trim(unitstr), dimensions='mode,energy,q')
        call h5%store_data(bs%selfenergy_imag, h5%file_id, &
                            'imaginary_self_energy', enhet=trim(unitstr), dimensions='mode,energy,q')
        bs%selfenergy_real = bs%selfenergy_real/unitfactor
        bs%selfenergy_imag = bs%selfenergy_imag/unitfactor
    end if

    if ( allocated(bs%dielectric_tensor_imag) ) then
        call h5%store_data(bs%dielectric_tensor_imag, h5%file_id, &
                            'dielectric_tensor_im', enhet=trim(unitstr), dimensions='mode,energy,q')
        call h5%store_data(bs%dielectric_tensor_real, h5%file_id, &
                            'dielectric_tensor_re', enhet=trim(unitstr), dimensions='mode,energy,q')
    endif

    ! Close the file
    call h5%close_file()
    call h5%destroy(__FILE__, __LINE__)
end subroutine

end module
