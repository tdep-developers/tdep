submodule(lo_dielectric) lo_dielectric_setup
!! Helper routines for Raman/IR stuff
implicit none
contains

!> pre-calculate matrix elements and such for dielectric calculations.
module subroutine initialize(dir, di, p, qp, dr, fc, fct, n_energy, temperature, mw, mem, verbosity)
    !> helper container
    class(lo_dielectric_response), intent(out) :: dir
    !> interaction tensors
    type(lo_dielectric_tensor), intent(in) :: di
    !> structure
    type(lo_crystalstructure), intent(in) :: p
    !> q-point mesh
    class(lo_qpoint_mesh), intent(in) :: qp
    !> polariton dispersions
    type(lo_polariton_dispersions), intent(in) :: dr
    !> forceconstant
    type(lo_forceconstant_secondorder), intent(inout) :: fc
    !> third order forceconstant
    type(lo_forceconstant_thirdorder), intent(in) :: fct
    !> number of energy points
    integer, intent(in) :: n_energy
    !> temperature
    real(r8), intent(in) :: temperature
    !> mpi helper
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem
    !> talk a lot?
    integer, intent(in) :: verbosity

    real(r8) :: t0, t1
    type(lo_polariton_qpoint) :: polariton
    complex(r8), dimension(:, :), allocatable :: buf_ir_1
    complex(r8), dimension(:, :, :), allocatable :: buf_raman_1
    complex(r8), dimension(:, :, :, :), allocatable :: buf_ir_2
    complex(r8), dimension(:, :, :, :), allocatable :: buf_raman_2
    complex(r8), dimension(:, :, :, :), allocatable :: buf_phi

    complex(r8), dimension(:,:), allocatable :: ugv1
    complex(r8), dimension(:,:,:), allocatable :: ugv2
!     real(r8), dimension(:, :, :), allocatable :: sym9, sym81

    t0 = walltime()
    t1 = t0

    init: block
        !integer :: i

        if ( mw%talk ) then
            write(*,*) ''
            write(*,*) 'RAMAN/IR MATRIX ELEMENTS'
        endif

        ! Space for matrix elements
        allocate (dir%cmp_irI(9, dr%n_mode))
        allocate (dir%cmp_irII(9, dr%n_mode, dr%n_mode, qp%n_full_point))
        allocate (dir%cmp_irIII(9, dr%n_mode, dr%n_mode, dr%n_mode, qp%n_full_point))
        allocate (dir%cmp_rmI(81, dr%n_mode))
        allocate (dir%cmp_rmII(81, dr%n_mode, dr%n_mode, qp%n_full_point))
        dir%cmp_irI = 0.0_r8
        dir%cmp_irII = 0.0_r8
        dir%cmp_irIII = 0.0_r8
        dir%cmp_rmI = 0.0_r8
        dir%cmp_rmII = 0.0_r8

        ! Space for intensities
        allocate (dir%chi_tensor_zero(3, 3,  n_energy, dr%n_mode))
        allocate (dir%chi_tensor_one(3, 3,   n_energy, dr%n_mode))
        allocate (dir%chi_tensor_two(3, 3,   n_energy))
        allocate (dir%chi_tensor_three(3, 3, n_energy))
        dir%chi_tensor_zero  = 0.0_r8
        dir%chi_tensor_one   = 0.0_r8
        dir%chi_tensor_two   = 0.0_r8
        dir%chi_tensor_three = 0.0_r8

        allocate (dir%I_tensor_zero(81, n_energy, dr%n_mode))
        allocate (dir%I_tensor_one (81, n_energy, dr%n_mode))
        allocate (dir%I_tensor_two (81, n_energy, dr%n_mode, dr%n_mode))
        dir%I_tensor_zero = 0.0_r8
        dir%I_tensor_one = 0.0_r8
        dir%I_tensor_two = 0.0_r8

        ! Space for intermediate buffers
        call mem%allocate(buf_ir_1, [3, dr%n_mode], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(buf_ir_2, [3, dr%n_mode, dr%n_mode, qp%n_full_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(buf_raman_1, [3, 3, dr%n_mode], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(buf_raman_2, [9, dr%n_mode, dr%n_mode, qp%n_full_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(buf_phi, [dr%n_mode, dr%n_mode, dr%n_mode, qp%n_irr_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        buf_ir_1 = 0.0_r8
        buf_ir_2 = 0.0_r8
        buf_raman_1 = 0.0_r8
        buf_raman_2 = 0.0_r8
        buf_phi = 0.0_r8

        ! Space for eigenvectors? I'll yank out the phonon part
        call mem%allocate(ugv1, [3*p%na, dr%n_mode], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(ugv2, [3*p%na, dr%n_mode, qp%n_full_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        ugv1=0.0_r8
        ugv2=0.0_r8

        ! ! Rotation matrices
        ! call mem%allocate(sym9, [9, 9, p%sym%n], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        ! call mem%allocate(sym81, [81, 81, p%sym%n], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        ! sym9 = 0.0_r8
        ! sym81 = 0.0_r8
        ! do i = 1, p%sym%n
        !     sym9(:, :, i) = lo_expandoperation_pair(p%sym%op(i)%m)
        !     sym81(:, :, i) = lo_expandoperation_quartet(p%sym%op(i)%m)
        ! end do
    end block init

    ! Fiddle with eigenvectors a little bit
    fixeigenvectors: block
        type(lo_qpoint) :: qpoint
        type(lo_phonon_dispersions_qpoint) :: phonon
        type(lo_photon_qpoint) :: photon
        integer :: imode, i, iq

        qpoint%r = 0.0_r8
        call lo_get_small_group_of_qpoint(qpoint, p)
        call phonon%generate(fc, p, mem, qpoint)
        call photon%generate(p, fc, qpoint)
        call polariton%generate(phonon, photon, p, fc, mem, qpoint)

        do imode=1,dr%n_mode
        do i=1,p%na*3
            ugv1(i,imode)=polariton%theta(i,imode)
        enddo
        enddo

        do iq=1,qp%n_full_point
        do imode=1,dr%n_mode
        do i=1,p%na*3
            ugv2(i,imode,iq)=dr%aq(iq)%theta(i,imode)
        enddo
        enddo
        enddo

        if (verbosity .gt. 0) then
            t1 = walltime()
            write (lo_iou, *) '... transformed eigenvectors (', tochar(t1 - t0), 's)'
            t0 = t1
        end if
    end block fixeigenvectors

    ! Get the lowest order matrix elements, these will be used in several places.
    order1: block
        integer :: imode

        buf_ir_1 = 0.0_r8
        buf_raman_1 = 0.0_r8
        do imode = 1, dr%n_mode
            buf_ir_1(:, imode) = di%polarization_matrixelement_firstorder(ugv1(:, imode))
            buf_raman_1(:, :, imode) = di%epsilon_matrixelement_firstorder(ugv1(:, imode))
        end do

        if (verbosity .gt. 0) then
            t1 = walltime()
            write (lo_iou, *) '... got lowest order matrix elements (', tochar(t1 - t0), 's)'
            t0 = t1
        end if
    end block order1

    ! second order matrix elements, a lot of them
    order2: block
        complex(r8), dimension(:, :), allocatable :: pretransform_rm2
        complex(r8), dimension(:, :), allocatable :: pretransform_ir2
        complex(r8), dimension(:), allocatable :: pretransform_phi3
        complex(r8), dimension(:), allocatable :: outerprod1, outerprod2
        complex(r8) :: cv9(9), cv3(3)
        real(r8), dimension(3) :: qv1, qv2
        integer :: ctr, ib1, ib2, ib3, iq, nb

        nb=p%na*3
        call mem%allocate(pretransform_rm2, [9, nb**2], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(pretransform_ir2, [3, nb**2], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(pretransform_phi3, nb**3, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(outerprod1, nb**2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%allocate(outerprod2, nb**3, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        pretransform_rm2 = 0.0_r8
        pretransform_ir2 = 0.0_r8
        pretransform_phi3 = 0.0_r8
        outerprod1 = 0.0_r8
        outerprod2 = 0.0_r8

        if (verbosity .gt. 0) then
            call lo_progressbar_init()
        end if

        ctr = 0
        do iq = 1, qp%n_full_point
            ! Start pre-transforming.
            qv1 = qp%ap(iq)%r
            qv2 = -qv1

            ! Makes the most sense to have parallelism here, before the pretransforms to not do them many times
            ctr = ctr + 1
            if (mod(ctr, mw%n) .ne. mw%r) cycle

            if (di%n_eps_pair .gt. 0) then
                call di%pretransform_epsilon_secondorder(qv1, pretransform_rm2)
            end if

            if (di%n_Z_pair .gt. 0) then
                call di%pretransform_Z_secondorder(qv1, pretransform_ir2)
            end if

            ! ! If either of the pair terms are nonzero we need the three-phonon guys
            ! if (di%n_Z_pair .gt. 0 .or. di%n_eps_pair .gt. 0) then
            !     call fct%pretransform(qv1, qv2, pretransform_phi3)
            ! end if

            ! Now actually calculate the matrix elements. Do the IR and Raman ones first.
            do ib1 = 1, dr%n_mode
            do ib2 = 1, dr%n_mode
                ! Now ... fancy outer product thing for Raman 2 and IR 2, basically
                ! nu1 \otimes nu2, with conjugation.
                outerprod1 = 0.0_r8
                call zgerc(nb, nb, (1.0_r8, 0.0_r8), ugv2(:, ib2, iq), 1, ugv2(:, ib1, iq), 1, outerprod1, nb)
                outerprod1 = conjg(outerprod1)
                ! And get the actual matrix elements
                call zgemv('N', 9, nb*nb, (1.0_r8, 0.0_r8), pretransform_rm2, 9, outerprod1, 1, (0.0_r8, 0.0_r8), cv9, 1)
                call zgemv('N', 3, nb*nb, (1.0_r8, 0.0_r8), pretransform_ir2, 3, outerprod1, 1, (0.0_r8, 0.0_r8), cv3, 1)
                buf_ir_2(:, ib1, ib2, iq) = cv3
                buf_raman_2(:, ib1, ib2, iq) = cv9
            end do
            end do

            ! ! And now the three-phonon guys. There is a chance that this is correct.
            ! do ib3 = 1, dr%n_mode ! mode at Gamma!
            ! do ib1 = 1, dr%n_mode ! mode at q
            !     outerprod1 = 0.0_r8
            !     call zgeru(dr%n_mode, dr%n_mode, (1.0_r8, 0.0_r8), dh%ugv(:, ib1, iq), 1, dh%ugv_gamma(:, ib3), 1, outerprod1, dr%n_mode)
            !     do ib2 = 1, dr%n_mode ! mode at -q
            !         if (wp%omega(ib2) .lt. lo_freqtol) cycle
            !         outerprod2 = 0.0_r8
            !         call zgerc(dr%n_mode, dr%n_mode*dr%n_mode, (1.0_r8, 0.0_r8), dh%ugv(:, ib2, iq), 1, outerprod1, 1, outerprod2, dr%n_mode)
            !         buf_phi(ib1, ib2, ib3, iq) = dot_product(outerprod2, pretransform_phi3)
            !     end do
            ! end do
            ! end do

            if (verbosity .gt. 0 .and. iq .lt. qp%n_irr_point) then
                call lo_progressbar(' ... second order matrix elements', iq, qp%n_irr_point, walltime() - t0)
            end if
        end do

        call mw%allreduce('sum', buf_ir_2)
        call mw%allreduce('sum', buf_raman_2)
        !call mw%allreduce('sum', buf_phi)

        if (verbosity .gt. 0) then
            t1 = walltime()
            call lo_progressbar(' ... second order matrix elements', qp%n_irr_point, qp%n_irr_point, t1 - t0)
            t0 = t1
        end if

        call mem%deallocate(pretransform_rm2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%deallocate(pretransform_ir2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%deallocate(pretransform_phi3, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%deallocate(outerprod1, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        call mem%deallocate(outerprod2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    end block order2

    ! build the compound matrix elements
    compound: block
        real(r8), dimension(81) :: m81a, m81b, m81c
        real(r8), dimension(9) :: m9a, m9b, m9c
        integer :: iq, ctr
        integer :: ix, iy, iz, iu, ia, ib, ii, iop, i, ib1, ib2, ib3

        if (verbosity .gt. 0) then
            call lo_progressbar_init()
        end if

        ! First the easy lowest order guys
        dir%cmp_irI = 0.0_r8
        dir%cmp_rmI = 0.0_r8
        do ib1 = 1, dr%n_mode
            if (mod(ib1, mw%n) .ne. mw%r) cycle
            do ix = 1, 3
            do iy = 1, 3
                ii = (ix - 1)*3 + iy
                dir%cmp_irI(ii, ib1) = real(buf_ir_1(ix, ib1)*conjg(buf_ir_1(iy, ib1)), r8)
            end do
            end do

            do ix = 1, 3
            do iy = 1, 3
            do iz = 1, 3
            do iu = 1, 3
                ii = iu + (iz - 1)*3 + (iy - 1)*9 + (ix - 1)*27
                dir%cmp_rmI(ii, ib1) = real(buf_raman_1(ix, iy, ib1)*conjg(buf_raman_1(iz, iu, ib1)), r8)
            end do
            end do
            end do
            end do
        end do
        call mw%allreduce('sum', dir%cmp_irI)
        call mw%allreduce('sum', dir%cmp_rmI)

        ! Build all the annoying guys
        dir%cmp_rmII = 0.0_r8
        dir%cmp_irII = 0.0_r8
        ctr = 0
        do iq = 1, qp%n_full_point

            do ib1 = 1, dr%n_mode
            do ib2 = 1, dr%n_mode
                ! Think about where to put MPI guy
                ctr = ctr + 1
                if (mod(ctr, mw%n) .ne. mw%r) cycle

                if (di%n_eps_pair .gt. 0) then
                    do ix = 1, 3
                    do iy = 1, 3
                    do iz = 1, 3
                    do iu = 1, 3
                        ia = (ix - 1)*3 + iy
                        ib = (iz - 1)*3 + iu
                        ii = iu + (iz - 1)*3 + (iy - 1)*9 + (ix - 1)*27
                        m81a(ii) = real(buf_raman_2(ia, ib1, ib2, iq)*conjg(buf_raman_2(ib, ib1, ib2, iq)), r8)
                        !m81b(ii) = real(conjg(buf_raman_2(ia, ib1, ib2, iq))*buf_raman_2(ib, ib1, ib2, iq), r8)
                    end do
                    end do
                    end do
                    end do
                    dir%cmp_rmII(:, ib1, ib2, iq) = m81a

                    ! m81c = 0.0_r8
                    ! do i = 1, qp%ip(iq)%n_full_point
                    !     iop = qp%ip(iq)%operation_full_point(i)
                    !     ! No idea how this works. Uuuh.
                    !     if (iop .gt. 0) then
                    !         call dgemv('N', 81, 81, 1.0_r8, sym81(:, :, iop), 81, m81a, 1, 1.0_r8, m81c, 1)
                    !     else
                    !         call dgemv('N', 81, 81, 1.0_r8, sym81(:, :, -iop), 81, m81b, 1, 1.0_r8, m81c, 1)
                    !     end if
                    ! end do
                    ! dh%cmp_rmII(:, ib1, ib2, iq) = m81c/real(qp%ip(iq)%n_full_point, r8)
                end if

                if (di%n_Z_pair .gt. 0) then
                    do ix = 1, 3
                    do iy = 1, 3
                        ia = (ix - 1)*3 + iy
                        m9a(ia) = real(buf_ir_2(ix, ib1, ib2, iq)*conjg(buf_ir_2(iy, ib1, ib2, iq)), r8)
                        !m9b(ia) = real(conjg(buf_ir_2(ix, ib1, ib2, iq))*buf_ir_2(iy, ib1, ib2, iq), r8)
                    end do
                    end do
                    dir%cmp_irII(:, ib1, ib2, iq) = m9a

                    ! m9c = 0.0_r8
                    ! do i = 1, qp%ip(iq)%n_full_point
                    !     iop = qp%ip(iq)%operation_full_point(i)
                    !     ! No idea how this works. Uuuh.
                    !     if (iop .gt. 0) then
                    !         call dgemv('N', 9, 9, 1.0_r8, sym9(:, :, iop), 9, m9a, 1, 1.0_r8, m9c, 1)
                    !     else
                    !         call dgemv('N', 9, 9, 1.0_r8, sym9(:, :, -iop), 9, m9b, 1, 1.0_r8, m9c, 1)
                    !     end if
                    ! end do
                    ! dh%cmp_irII(:, ib1, ib2, iq) = m9c/real(qp%ip(iq)%n_full_point, r8)
                end if

                ! Annoying guys with three indices
                ! if (di%n_Z_singlet .gt. 0 .and. di%n_Z_pair .gt. 0) then
                !     do ib3 = 1, dr%n_mode ! mode at Gamma
                !         if (wp%omega(ib3) .lt. lo_freqtol) cycle
                !         do ix = 1, 3
                !         do iy = 1, 3
                !             ia = (ix - 1)*3 + iy
                !             m9a(ia) = real(buf_ir_2(ix, ib1, ib2, iq)*buf_ir_1(iy, ib3), r8)
                !             m9b(ia) = aimag(buf_ir_2(iy, ib1, ib2, iq)*buf_ir_1(ix, ib3)) !,r8)
                !         end do
                !         end do
                !         m9c = 0.0_r8
                !         do i = 1, qp%ip(iq)%n_full_point
                !             iop = qp%ip(iq)%operation_full_point(i)
                !             ! No idea how this works. Uuuh.
                !             if (iop .gt. 0) then
                !                 call dgemv('N', 9, 9, 1.0_r8, sym9(:, :, iop), 9, m9a, 1, 1.0_r8, m9c, 1)
                !             else
                !                 call dgemv('N', 9, 9, 1.0_r8, sym9(:, :, -iop), 9, m9b, 1, 1.0_r8, m9c, 1)
                !             end if
                !         end do
                !         m9c = m9c*real(buf_phi(ib1, ib2, ib3, iq), r8)/real(qp%ip(iq)%n_full_point, r8)
                !         dh%cmp_irIII(:, ib1, ib2, ib3, iq) = m9c

                !     end do
                ! end if
            end do
            end do

            if (verbosity .gt. 0 .and. iq .lt. qp%n_irr_point) then
                call lo_progressbar(' ... compound matrix elements', iq, qp%n_irr_point, walltime() - t0)
            end if
        end do

        ! Sync across ranks
        call mw%allreduce('sum', dir%cmp_rmII)
        call mw%allreduce('sum', dir%cmp_irII)
        call mw%allreduce('sum', dir%cmp_irIII)

        if (verbosity .gt. 0) then
            t1 = walltime()
            call lo_progressbar(' ... compound matrix elements', qp%n_irr_point, qp%n_irr_point, t1 - t0)
            t0 = t1
        end if
    end block compound

!     ! While I have the matrix elements, calculate the thermal contribution
!     thermalavg: block
!         real(r8), dimension(9) :: v0, v1, w0
!         real(r8) :: n
!         integer :: iq, imode, ctr, i, iop

!         if (verbosity .gt. 0) call lo_progressbar_init()

!         ctr = 0
!         w0 = 0.0_r8
!         do iq = 1, qp%n_irr_point
!         do imode = 1, dr%n_mode
!             ctr = ctr + 1
!             if (mod(ctr, mw%n) .ne. mw%r) cycle
!             n = lo_planck(temperature, dr%iq(iq)%omega(imode))
!             v0 = 0.0_r8
!             v1 = real(buf_raman_2(:, imode, imode, iq), r8)
!             do i = 1, qp%ip(iq)%n_full_point
!                 iop = qp%ip(iq)%operation_full_point(i)
!                 ! No idea how this works. Uuuh.
!                 if (iop .gt. 0) then
!                     call dgemv('N', 9, 9, 1.0_r8, sym9(:, :, iop), 9, v1, 1, 1.0_r8, v0, 1)
!                 else
!                     call dgemv('N', 9, 9, 1.0_r8, sym9(:, :, -iop), 9, v1, 1, 1.0_r8, v0, 1)
!                 end if
!             end do
!             v0 = v0/real(qp%ip(iq)%n_full_point, r8)
!             w0 = w0 + (2*n + 1)*v0*qp%ip(iq)%integration_weight
!             if (verbosity .gt. 0 .and. ctr .lt. qp%n_irr_point*dr%n_mode) then
!                 call lo_progressbar(' ... thermal dielectric constant', ctr, qp%n_irr_point*dr%n_mode, walltime() - t0)
!             end if
!         end do
!         end do

!         call mw%allreduce('sum', w0)
!         ! Average over symmetry operations to be on the safe side.
!         v0 = 0.0_r8
!         do iop = 1, p%sym%n
!             call dgemv('N', 9, 9, 1.0_r8, sym9(:, :, iop), 9, w0, 1, 1.0_r8, v0, 1)
!         end do
!         v0 = lo_chop(v0/real(p%sym%n, r8), 1E-12_r8)

!         deltaeps = lo_unflatten_2tensor(v0)
!         !m0=I3-m0*4*lo_pi/volume
!         ! Convert to raw derivatives to epsilon?
!         ! I do not add the +1 here, since otherwise it will be double-counted.
!         ! it is already included in the baseline.
!         deltaeps = -deltaeps*4*lo_pi/p%volume
!         !do i=1,3
!         !    deltaeps(i,i)=deltaeps(i,i)+1.0_r8
!         !enddo

!         if (verbosity .gt. 0) then
!             t1 = walltime()
!             call lo_progressbar(' ... thermal dielectric constant', qp%n_irr_point, qp%n_irr_point, t1 - t0)
!             t0 = t1
!         end if

!     end block thermalavg

!     ! And some cleanup at the end
!     call mem%deallocate(buf_ir_1, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
!     call mem%deallocate(buf_ir_2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
!     call mem%deallocate(buf_raman_1, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
!     call mem%deallocate(buf_raman_2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
!     call mem%deallocate(buf_phi, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
!     call mem%deallocate(sym9, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
!     call mem%deallocate(sym81, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
! end subroutine

! subroutine spherically_averaged_firstorder_IR_matrixelements(fc, p, di, sym9, cmp, mw, mem)
!     !> forceconstant
!     type(lo_forceconstant_secondorder), intent(inout) :: fc
!     !> structure
!     type(lo_crystalstructure), intent(in) :: p
!     !> dielectric stuff
!     type(lo_dielectric_tensor), intent(in) :: di
!     !> how many points for the spherical average
!     !integer, intent(in) :: npts
!     !> symmetry operations
!     real(r8), dimension(:, :, :), intent(in) :: sym9
!     !> first order compound matrix elements (xyz^2,n_mode)
!     real(r8), dimension(:, :), intent(out) :: cmp
!     !> MPI helper
!     type(lo_mpi_helper), intent(inout) :: mw
!     !> memory tracker
!     type(lo_mem_helper), intent(inout) :: mem

!     integer, parameter :: npts = 1000 ! Seems to be more than enough.
!     type(lo_phonon_dispersions_qpoint) :: wp
!     real(r8), dimension(:, :), allocatable :: buf_cmp1, buf_cmp2
!     real(r8), dimension(:, :), allocatable :: qdir
!     real(r8), dimension(3, 3) :: m0
!     real(r8), dimension(9) :: w0
!     real(r8), dimension(3) :: v0
!     integer :: iq, imode, jmode, iatom, ix, ialpha, i, iop

!     ! Get some points on a sphere
!     call mem%allocate(qdir, [3, npts], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
!     call mem%allocate(buf_cmp1, [9, p%na*3], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
!     call mem%allocate(buf_cmp2, [9, p%na*3], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
!     qdir = 0.0_r8
!     buf_cmp1 = 0.0_r8
!     buf_cmp2 = 0.0_r8
!     if (mw%r .eq. mw%n - 1) then
!         call lo_points_on_sphere(qdir)
!     end if
!     call mw%bcast(qdir, from=mw%n - 1)

!     ! Start averaging
!     do iq = 1, npts
!         if (mod(iq, mw%n) .ne. mw%r) cycle

!         call wp%generate(fc, p, mem, qvec=[0.0_r8, 0.0_r8, 0.0_r8], qdirection=qdir(:, iq))

!         buf_cmp1 = 0.0_r8
!         do imode = 1, p%na*3
!             if (wp%omega(imode) .lt. lo_freqtol) cycle
!             ! Scale eigenvector
!             do iatom = 1, p%na
!             do ix = 1, 3
!                 ialpha = (iatom - 1)*3 + ix
!                 wp%egv(ialpha, imode) = wp%egv(ialpha, imode)*p%invsqrtmass(iatom)/sqrt(2.0_r8*wp%omega(imode))
!             end do
!             end do
!             ! Get matrix element
!             v0 = real(di%polarization_matrixelement_firstorder(wp%egv(:, imode)), r8)
!             m0 = lo_outerproduct(v0, v0)
!             buf_cmp1(:, imode) = lo_flattentensor(m0)
!         end do
!         ! Take care of degeneracies?
!         do imode = 1, p%na*3
!             if (wp%omega(imode) .lt. lo_freqtol) cycle
!             w0 = 0.0_r8
!             do i = 1, wp%degeneracy(imode)
!                 jmode = wp%degenmode(i, imode)
!                 w0 = w0 + buf_cmp1(:, jmode)/real(wp%degeneracy(imode), r8)
!             end do
!             do i = 1, wp%degeneracy(imode)
!                 jmode = wp%degenmode(i, imode)
!                 buf_cmp1(:, jmode) = w0
!             end do
!         end do
!         ! Accumulate
!         buf_cmp2 = buf_cmp2 + buf_cmp1
!     end do

!     ! Sync over ranks
!     call mw%allreduce('sum', buf_cmp2)
!     buf_cmp2 = buf_cmp2/real(npts, r8)

!     ! Make sure we obey the proper symmetries?
!     do imode = 1, p%na*3
!         w0 = 0.0_r8
!         do iop = 1, p%sym%n
!             call dgemv('N', 9, 9, 1.0_r8, sym9(:, :, iop), 9, buf_cmp2(:, imode), 1, 1.0_r8, w0, 1)
!         end do
!         buf_cmp2(:, imode) = lo_chop(w0/real(p%sym%n, r8), 1E-10_r8)
!     end do
!     cmp = buf_cmp2

!     ! And cleanup
!     call mem%deallocate(qdir, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
!     call mem%deallocate(buf_cmp1, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
!     call mem%deallocate(buf_cmp2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

    ! Some cleanup
    call mem%deallocate(buf_ir_1, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    call mem%deallocate(buf_ir_2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    call mem%deallocate(buf_raman_1, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    call mem%deallocate(buf_raman_2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    call mem%deallocate(buf_phi, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    call mem%deallocate(ugv1, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    call mem%deallocate(ugv2, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

    ! if ( mw%talk ) write(*,*) 'done here for now ',__FILE__,__LINE__
    ! call mw%destroy()
    ! stop

end subroutine

end submodule
