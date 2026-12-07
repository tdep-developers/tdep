submodule(lo_polariton_dispersion_relations) lo_polariton_dispersion_relations_generate
implicit none
contains

module subroutine generate_dispersions(dr,qp,fc,p,mw,mem,verbosity)
    !> polariton dispersions
    class(lo_polariton_dispersions), intent(out) :: dr
    !> qpoint mesh
    class(lo_qpoint_mesh), intent(inout) :: qp
    !> second order force constant
    type(lo_forceconstant_secondorder), intent(inout) :: fc
    !> crystal structure
    type(lo_crystalstructure), intent(inout) :: p
    !> MPI communicator
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem
    !> how much to talk
    integer, intent(in) :: verbosity

    real(r8) :: timer,t0,t1

    ! start timers
    timer = walltime()
    t0 = timer
    t1 = timer

    ! start by figuring out what to do
    initandheuristics: block
        integer :: n_component
        integer :: q

        ! Check that all the info is consistent
        if (p%info%havespacegroup .eqv. .false.) then
            call lo_stop_gracefully(['Need spacegroup for generating phonon dispersions.'], &
                                    lo_exitcode_param, __FILE__, __LINE__, mw%comm)
        end if

        ! Say what we are going to do, perhaps?
        if (verbosity .gt. 0) then
            write (lo_iou, *) ''
            write (lo_iou, *) 'Calculating full polariton dispersion relations over ', tochar(mw%n), ' MPI ranks'
        end if

        ! Some general things that are good to store.
        dr%n_mode = p%na*3+2
        n_component = p%na*3+3

        ! Make some space
        allocate (dr%iq(qp%n_irr_point))
        do q = 1, qp%n_irr_point
            allocate (dr%iq(q)%omega(dr%n_mode))
            allocate (dr%iq(q)%U(dr%n_mode, dr%n_mode))
            allocate (dr%iq(q)%iU(dr%n_mode, dr%n_mode))
            allocate (dr%iq(q)%theta(n_component, dr%n_mode))
            allocate (dr%iq(q)%V(n_component, dr%n_mode))
            allocate (dr%iq(q)%iV(n_component, dr%n_mode))
            allocate (dr%iq(q)%vel(3, dr%n_mode))
            allocate (dr%iq(q)%projection(dr%n_mode))
            dr%iq(q)%omega = 0.0_r8
            dr%iq(q)%U = 0.0_r8
            dr%iq(q)%iU = 0.0_r8
            dr%iq(q)%theta = 0.0_r8
            dr%iq(q)%V = 0.0_r8
            dr%iq(q)%iV = 0.0_r8
            dr%iq(q)%vel = 0.0_r8
            dr%iq(q)%projection = 0.0_r8
        end do
        allocate (dr%aq(qp%n_full_point))
        do q = 1, qp%n_full_point
            allocate (dr%aq(q)%omega(dr%n_mode))
            allocate (dr%aq(q)%U(dr%n_mode, dr%n_mode))
            allocate (dr%aq(q)%iU(dr%n_mode, dr%n_mode))
            allocate (dr%aq(q)%theta(n_component, dr%n_mode))
            allocate (dr%aq(q)%V(n_component, dr%n_mode))
            allocate (dr%aq(q)%iV(n_component, dr%n_mode))
            allocate (dr%aq(q)%vel(3, dr%n_mode))
            allocate (dr%aq(q)%projection(dr%n_mode))
            dr%aq(q)%omega = 0.0_r8
            dr%aq(q)%U = lo_huge
            dr%aq(q)%iU = lo_huge
            dr%aq(q)%theta = 0.0_r8
            dr%aq(q)%V = 0.0_r8
            dr%aq(q)%iV = 0.0_r8
            dr%aq(q)%vel = 0.0_r8
            dr%aq(q)%projection = 0.0_r8
        end do
    end block initandheuristics

    ! Calculate the dispersions in the irreducible wedge
    irrwedge: block
        type(lo_phonon_dispersions_qpoint) :: dummy_phonon
        type(lo_photon_qpoint) :: dummy_photon

        integer :: q, qc, ctr

        ! Counter for progressbar
        ctr = 0
        do q = 1, qp%n_irr_point
            if (mod(q, mw%n) .eq. mw%r) ctr = ctr + 1
        end do

        if (verbosity .gt. 0) call lo_progressbar_init()
        qc = 0
        do q = 1, qp%n_irr_point
            ! Make it parallel
            if (mod(q, mw%n) .ne. mw%r) cycle
            ! Get bare photon and phonon
            call dummy_photon%generate(p, fc, qp%ip(q))
            call dummy_phonon%generate(fc, p, mem, qp%ip(q) )
            ! Get polariton
            call dr%iq(q)%generate(dummy_phonon,dummy_photon, p, fc, mem, qpoint=qp%ip(q))

            if (verbosity .gt. 0) then
                qc = qc + 1
                if (lo_trueNtimes(qc, 127, ctr)) call lo_progressbar(' ... irreducible dispersions', qc, ctr, walltime() - t0)
            end if
        end do
        ! And distribute it
        call allgather_irreducible(dr, mw, mem)
        ! maybe say that we are done?
        if (verbosity .gt. 0) then
            t1 = walltime()
            call lo_progressbar(' ... irreducible dispersions', ctr, ctr, t1 - t0)
            t0 = t1
        end if
    end block irrwedge

    ! Now get the rest of the dispersions. We do not calculate
    ! it, we rotate the irreducible to the full.
    fullzone: block
        complex(r8), dimension(:, :), allocatable :: rotmat
        complex(r8), dimension(:, :), allocatable :: phonon_rotmat
        integer :: i,j, q, qc, ctr, iqp, iop

        ! space for rotation matrix
        call mem%allocate(rotmat, [p%na*3+3,p%na*3+3], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(phonon_rotmat, [p%na*3,p%na*3], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        rotmat = 0.0_r8
        phonon_rotmat = 0.0_r8

        ! Counter for progressbar
        ctr = 0
        do q = 1, qp%n_full_point
            if (mod(q, mw%n) .eq. mw%r) ctr = ctr + 1
        end do

        if (verbosity .gt. 0) call lo_progressbar_init()
        qc = 0
        do q = 1, qp%n_full_point
            ! Make it parallel
            if (mod(q, mw%n) .ne. mw%r) cycle
            ! For each band, get the infomation from the irreducible wedge and
            ! transform it to the point in the full BZ. Which irreducible q-point is this?
            iqp = qp%ap(q)%irreducible_index
            ! What is s the operation that takes the point to the wedge?
            ! Positive iop means it's a straight operation, negative means
            ! we have to add time reversal.
            iop = qp%ap(q)%operation_from_irreducible
            if (iop .gt. 0) then
                ! eigenvector transformation matrix for the phonon part
                rotmat=0.0_r8
                phonon_rotmat=0.0_r8
                call lo_eigenvector_transformation_matrix(phonon_rotmat, p%rcart, qp%ip(iqp)%r, p%sym%op(abs(iop)))
                do j=1,p%na*3
                do i=1,p%na*3
                    rotmat(i,j)=phonon_rotmat(i,j)
                enddo
                enddo

                ! add the photon rotation at the end
                do i=1,3
                do j=1,3
                    rotmat(p%na*3 + i,p%na*3 + j)=p%sym%op( abs(iop) )%m(i,j)
                enddo
                enddo
                ! rotate the theta eigenvectors?
                ! question: will I ever need the U or iU vectors in the full wedge? I don't think so.
                ! Let's skip them for now.
                call lo_gemm(rotmat, dr%iq(iqp)%theta, dr%aq(q)%theta)
                do j = 1, dr%n_mode
                    dr%aq(q)%omega(j) = dr%iq(iqp)%omega(j)
                    ! Make sure the velocities have the proper symmetry
                    dr%aq(q)%vel(:, j) = lo_operate_on_vector(p%sym%op(abs(iop)), dr%iq(iqp)%vel(:, j), reciprocal=.true.)
                end do
            else
                ! Same thing, but now we have to time-reverse it
                rotmat=0.0_r8
                phonon_rotmat=0.0_r8
                call lo_eigenvector_transformation_matrix(phonon_rotmat, p%rcart, qp%ip(iqp)%r, p%sym%op(abs(iop)))
                ! add the photon rotation at the end
                do j=1,p%na*3
                do i=1,p%na*3
                    rotmat(i,j)=phonon_rotmat(i,j)
                enddo
                enddo
                do i=1,3
                do j=1,3
                    rotmat(p%na*3 + i,p%na*3 + j)=p%sym%op( abs(iop) )%m(i,j)
                enddo
                enddo
                ! rotate the eigenvectors
                call lo_gemm(rotmat, dr%iq(iqp)%theta, dr%aq(q)%theta)
                dr%aq(q)%theta=conjg(dr%aq(q)%theta)
                do j = 1, dr%n_mode
                    dr%aq(q)%omega(j) = dr%iq(iqp)%omega(j)
                    ! ! Make sure the velocities have the proper symmetry. Note negative sign here.
                    dr%aq(q)%vel(:, j) = -lo_operate_on_vector(p%sym%op(abs(iop)), dr%iq(iqp)%vel(:, j), reciprocal=.true.)
                end do
            end if

            if (verbosity .gt. 0) then
                qc = qc + 1
                if (lo_trueNtimes(qc, 127, ctr)) call lo_progressbar(' ... full dispersions', qc, ctr, walltime() - t0)
            end if
        end do

        ! and communicate it
        call allgather_fullmesh(dr, mw, mem)

        ! Cleanup
        call mem%deallocate(rotmat, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%deallocate(phonon_rotmat, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

        if (verbosity .gt. 0) then
            t1 = walltime()
            call lo_progressbar(' ... full dispersions', qp%n_full_point, qp%n_full_point, t1 - t0)
            t0 = t1
        end if
    end block fullzone

    ! Get the default smearing parameters, per band
    baselinesmearing: block
        real(r8), dimension(:), allocatable :: x
        real(r8) :: f0
        integer :: imode, iqp

        ! Find min and max frequency, always useful.
        dr%omega_max = -lo_huge
        dr%omega_min = lo_huge
        do iqp = 1, qp%n_irr_point
        do imode = 1, dr%n_mode-2
            f0 = dr%iq(iqp)%omega(imode)
            if (abs(f0) .gt. lo_freqtol) dr%omega_min = min(dr%omega_min, f0)
            dr%omega_max = max(dr%omega_max, f0)
        end do
        end do

        ! Get the default smearing parameter for Gaussian integrations, per band.
        allocate (dr%default_smearing(dr%n_mode))
        dr%default_smearing = 0.0_r8

        call mem%allocate(x, qp%n_irr_point, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        x = 0.0_r8
        do imode = 1, dr%n_mode-2
            if (mod(imode, mw%n) .ne. mw%r) cycle
            ! get the energies for this band
            do iqp = 1, qp%n_irr_point
                x(iqp) = dr%iq(iqp)%omega(imode)
            end do
            ! sort it?
            call lo_qsort(x)
            ! find the largest separation
            f0 = 0.0_r8
            do iqp = 1, qp%n_irr_point - 1
                f0 = max(f0, abs(x(iqp + 1) - x(iqp)))
            end do
            dr%default_smearing(imode) = f0
        end do
        call mw%allreduce('max', dr%default_smearing)
        call mem%deallocate(x, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

        ! Now, if I havey very flat bands this can become slightly problematic
        ! and the DOS gets extremely spiky. So I set some sensible minimum
        ! value for the smearing.
        f0 = maxval(dr%default_smearing)/5.0_r8
        dr%default_smearing = max(dr%default_smearing, f0)
    end block baselinesmearing
end subroutine

!> Distribute irreducible q-points across MPI ranks
subroutine allgather_irreducible(dr, mw, mem)
    !> phonon dispersions
    type(lo_polariton_dispersions), intent(inout) :: dr
    !> mpi helper
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem

    character, dimension(:), allocatable :: sbuf, rbuf
    integer :: i, j, ctr, ctr_tot, pos

    ! Start counting bytes per rank that should be sent.
    ctr = 0
    do i = 1, size(dr%iq)
        if (mod(i, mw%n) .ne. mw%r) cycle
        ! first want I pack the q-index
        ctr = ctr + storage_size(i)/8
        ! then the rest of the q-point
        ctr = ctr + dr%aq(i)%size_packed()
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
    do i = 1, size(dr%iq)
        if (mod(i, mw%n) .ne. mw%r) cycle
        ! pack the index
        call mw%pack(i, sbuf, pos)
        ! pack the point
        call dr%iq(i)%pack_to_buf(sbuf, pos, mw)
    end do
    ! Now I can commence operation actual operation
    call mw%allgatherv(sbuf, rbuf, mw%ctr_size_per_rank, mw%ctr_offset_per_rank, __FILE__, __LINE__)
    ! Clear the send buffer
    call mem%deallocate(sbuf, persistent=.false., scalable=.true., file=__FILE__, line=__LINE__)
    ! Start unpacking
    pos = 0
    do j = 1, size(dr%iq)
        ! fetch which q-index is stored here
        call mw%unpack(i, rbuf, pos)
        ! unpack the point
        call dr%iq(i)%unpack_from_buf(rbuf, pos, mw)
    end do
    ! Clear the recieve buffer
    call mem%deallocate(rbuf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
end subroutine

!> Distribute full set of q-points across MPI ranks
subroutine allgather_fullmesh(dr, mw, mem)
    !> phonon dispersions
    type(lo_polariton_dispersions), intent(inout) :: dr
    !> mpi helper
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem

    character, dimension(:), allocatable :: sbuf, rbuf
    integer :: i, j, ctr, ctr_tot, pos

    ! Start counting bytes per rank that should be sent.
    ctr = 0
    do i = 1, size(dr%aq)
        if (mod(i, mw%n) .ne. mw%r) cycle
        ! first want I pack the q-index
        ctr = ctr + storage_size(i)/8
        ! then the rest of the q-point
        ctr = ctr + dr%aq(i)%size_packed()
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
    do i = 1, size(dr%aq)
        if (mod(i, mw%n) .ne. mw%r) cycle
        ! pack the index
        call mw%pack(i, sbuf, pos)
        ! pack the point
        call dr%aq(i)%pack_to_buf(sbuf, pos, mw)
    end do

    ! Now I can commence operation actual operation
    call mw%allgatherv(sbuf, rbuf, mw%ctr_size_per_rank, mw%ctr_offset_per_rank, __FILE__, __LINE__)

    ! Clear the send buffer
    call mem%deallocate(sbuf, persistent=.false., scalable=.true., file=__FILE__, line=__LINE__)
    ! Start unpacking
    pos = 0
    do j = 1, size(dr%aq)
        ! fetch which q-index is stored here
        call mw%unpack(i, rbuf, pos)
        ! unpack the point
        call dr%aq(i)%unpack_from_buf(rbuf, pos, mw)
    end do
    ! Clear the recieve buffer
    call mem%deallocate(rbuf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
end subroutine

end submodule