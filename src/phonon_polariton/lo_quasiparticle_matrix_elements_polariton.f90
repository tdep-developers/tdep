submodule(lo_quasiparticle_matrix_elements) lo_quasiparticle_matrix_elements_polariton
use konstanter, only: lo_frequency_hartree_to_thz
implicit none

!> helper to make things considerably faster
type flathelper
    !> eigenvectors?
    complex(r8), dimension(:, :), allocatable :: ugv1
    complex(r8), dimension(:, :, :), allocatable :: ugv2
    complex(r8), dimension(:, :, :), allocatable :: ugv3
    !> pre-transformed matrix element
    complex(r8), dimension(:), allocatable :: ptf_phi
    complex(r8), dimension(:), allocatable :: evp1
    complex(r8), dimension(:), allocatable :: evp2
end type

contains

!> Calculate all scattering rates
module subroutine generate_polariton(sr, qpoint, polariton, qp, dr, uc, fc, fct, &
    isoscatter, threephononscatter, eigenvectors, closedgrid, integration_type,&
    tmr, mw, mem, verbosity)
    !> scattering rates
    class(lo_quasiparticle_matrix_element_helper), intent(out) :: sr
    !> q-point in question
    type(lo_qpoint) :: qpoint
    !> harmonic properties at the relevant q-point
    type(lo_polariton_qpoint), intent(in) :: polariton
    !> qpoint mesh
    class(lo_qpoint_mesh), intent(in) :: qp
    !> polariton dispersions
    type(lo_polariton_dispersions), intent(in) :: dr
    !> crystal structure
    type(lo_crystalstructure), intent(in) :: uc
    !> second order forceconstant
    type(lo_forceconstant_secondorder), intent(inout) :: fc
    !> third order force constant
    type(lo_forceconstant_thirdorder), intent(in) :: fct
    !> calculate everything?
    logical, intent(in) :: isoscatter, threephononscatter, eigenvectors, closedgrid
    !> how are we going to integrate eventually, i.e. do we need to store group velocities?
    integer, intent(in) :: integration_type
    !> timer
    type(lo_timer), intent(inout) :: tmr
    !> MPI communicator
    type(lo_mpi_helper), intent(inout) :: mw
    !> Memory tracker
    type(lo_mem_helper), intent(inout) :: mem
    !> how much to talk
    integer, intent(in) :: verbosity

    ! Just keep a list of q3, temporarily
    type(flathelper) :: fh
    real(r8), dimension(:, :), allocatable :: qvec3
    complex(r8), dimension(:, :, :), allocatable :: egv3
    real(r8) :: timer, t0, t1

    ! Start timer
    timer = walltime()
    t0 = timer
    t1 = timer

    call tmr%tick()

    init: block
        integer :: i

        ! No symmetry at this point for polaritons.
        sr%atgamma = .false.
        ! Make a note that this if for polaritons
        sr%particle_type = PARTICLE_TYPE_POLARITON
        ! Store the smearing prefactors
        allocate(sr%default_smearing(dr%n_mode))
        sr%default_smearing=dr%default_smearing

        allocate (sr%omega1(dr%n_mode))
        allocate (sr%omega2(dr%n_mode, qp%n_full_point))
        sr%omega1=0.0_r8
        sr%omega2=0.0_r8

        allocate (sr%vel1(3, dr%n_mode))
        allocate (sr%vel2(3, dr%n_mode, qp%n_full_point))
        sr%vel1=0.0_r8
        sr%vel2=0.0_r8

        sr%omega1=polariton%omega
        sr%vel1=polariton%vel
        do i=1,qp%n_full_point
            sr%omega2(:,i)=dr%aq(i)%omega
            sr%vel2(:,:,i)=dr%aq(i)%vel
        enddo
    end block init

    ! First get the third frequency at all q-points
    if (threephononscatter) then
        thirdfreq: block
            type(lo_phonon_dispersions_qpoint) :: dummy_phonon
            type(lo_photon_qpoint) :: dummy_photon
            type(lo_polariton_qpoint) :: dummy_polariton
            type(lo_qpoint) :: dummy_qpoint
            real(r8), dimension(3) :: qv1, qv2, qv3, v0
            integer :: q, jq

            ! Make some space

            allocate (sr%omega3(dr%n_mode, qp%n_full_point))
            sr%omega3=0.0_r8

            allocate (sr%vel3(3, dr%n_mode, qp%n_full_point))
            sr%vel3=0.0_r8

            call mem%allocate(egv3, [uc%na*3+3, dr%n_mode, qp%n_full_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            call mem%allocate(qvec3, [3, qp%n_full_point], persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
            egv3 = 0.0_r8
            qvec3 = 0.0_r8

            ! Calculate all the frequencies and stuff for the third q-point
            do q = 1, qp%n_full_point
                ! Make it parallel
                if (mod(q, mw%n) .ne. mw%r) cycle

                if (closedgrid) then
                    ! A closed grid, fetch data from the grid for the third point
                    qv1 = qpoint%r
                    qv2 = qp%ap(q)%r
                    qv3 = -qv1 - qv2
                    qv3 = matmul(uc%inv_reciprocal_latticevectors, qv3)
                    qv3 = lo_clean_fractional_coordinates(qv3)
                    jq = index_on_grid(qp, qv3)
                    sr%omega3(:, q) = dr%aq(jq)%omega
                    sr%vel3(:, :, q) = dr%aq(jq)%vel
                    egv3(:, :, q) = dr%aq(jq)%theta
                    qvec3(:, q) = -qv1 - qv2
                else
                    ! Not a closed grid, just fetch everything.
                    ! Get the q-vectors
                    qv1 = qpoint%r
                    qv2 = qp%ap(q)%r
                    qv3 = -qv1 - qv2
                    dummy_qpoint%n_invariant_operation=-1
                    dummy_qpoint%r = qv3
                    ! Get harmonic things

                    ! Get bare photon and phonon
                    call dummy_photon%generate(uc, fc, dummy_qpoint)
                    call dummy_phonon%generate(fc, uc, mem, dummy_qpoint )
                    call dummy_polariton%generate(dummy_phonon, dummy_photon, uc, fc, mem, dummy_qpoint)

                    ! Store non-interacting quantities
                    sr%omega3(:, q) = dummy_polariton%omega
                    sr%vel3(:, :, q) = dummy_polariton%vel
                    egv3(:, :, q) = dummy_polariton%theta
                    qvec3(:, q) = qv3
                end if
            end do
            ! sync
            !call mw%allreduce('sum', sr%omega2)
            call mw%allreduce('sum', sr%omega3)
            !call mw%allreduce('sum', sr%vel2)
            call mw%allreduce('sum', sr%vel3)
            call mw%allreduce('sum', egv3)
            call mw%allreduce('sum', qvec3)
            if (verbosity .gt. 0) then
                t1 = walltime()
                write (*, *) ''
                write (*, *) "... got q'' frequencies (", tochar(t1 - t0), "s)"
                t0 = t1
            end if
        end block thirdfreq
    end if

    call tmr%tock("q'' harmonic properties")

    ! I pre-chop vectors into only the phonon part!
    pretransform: block
        real(r8) :: thres
        integer :: nb,iq,imode

        thres=dr%omega_min*0.5_r8

        nb=uc%na*3

        allocate (fh%ugv1(nb, dr%n_mode))
        allocate (fh%ugv2(nb, dr%n_mode, qp%n_full_point))
        fh%ugv1 = 0.0_r8
        fh%ugv2 = 0.0_r8

        do imode=1,dr%n_mode
            if ( polariton%omega(imode) .gt. thres ) then
                fh%ugv1(:,imode)=polariton%theta(1:nb,imode)
            endif
        enddo
        do iq=1,qp%n_full_point
            do imode=1,dr%n_mode
                if ( dr%aq(iq)%omega(imode) .gt. thres ) then
                    fh%ugv2(:,imode,iq)=dr%aq(iq)%theta(1:nb,imode)
                endif
            enddo
        enddo

        if (threephononscatter) then
            allocate (fh%ugv3(nb, dr%n_mode, qp%n_full_point))
            fh%ugv3 = 0.0_r8
            do iq=1,qp%n_full_point
                do imode=1,dr%n_mode
                    if ( sr%omega3(imode,iq) .gt. thres ) then
                        fh%ugv3(:,imode,iq)=egv3(1:nb,imode,iq)
                    endif
                enddo
            enddo

            ! Space for outer-producted eigenvectors?
            allocate (fh%evp1(nb**2))
            allocate (fh%evp2(nb**3))
            fh%evp1 = 0.0_r8
            fh%evp2 = 0.0_r8
            ! Space for the pre-transformed phi
            allocate (fh%ptf_phi(nb**3))
            fh%ptf_phi = 0.0_r8
        end if

        if (verbosity .gt. 0) then
            t1 = walltime()
            write (*, *) "... pretransformed and made temporary space (", tochar(t1 - t0), "s)"
            t0 = t1
        end if
    end block pretransform
    call tmr%tock("eigenvector scaling")

    ! Then the isotope scattering rates
    if (isoscatter) then
        isosc: block
            integer :: q, b1, b2, l

            if (verbosity .gt. 0) call lo_progressbar_init()

            allocate (sr%psi_iso(dr%n_mode, dr%n_mode, qp%n_full_point))
            sr%psi_iso = 0.0_r8
            l = 0
            do q = 1, qp%n_full_point
                do b1 = 1, dr%n_mode
                do b2 = 1, dr%n_mode
                    l = l + 1
                    ! this is how I distribute over MPI
                    if (mod(l, mw%n) .ne. mw%r) cycle
                    sr%psi_iso(b1, b2, q) = isotope_scattering_strength(uc, polariton%theta(:, b1), dr%aq(q)%theta(:, b2), polariton%omega(b1), dr%aq(q)%omega(b2))
                end do
                end do
                if (verbosity .gt. 0) then
                    if (lo_trueNtimes(q, 127, qp%n_full_point)) call lo_progressbar(' ... isotope matrixelements', q, qp%n_full_point)
                end if
            end do

            ! sum it up
            call mw%allreduce('sum', sr%psi_iso)

            if (verbosity .gt. 0) call lo_progressbar(' ... isotope matrixelements', qp%n_full_point, qp%n_full_point, walltime() - t0)
        end block isosc
    end if

    call tmr%tock("isotope matrix elements")

    ! get the three-particle matrix elements
    if (threephononscatter) then
        threephsc2: block
            real(r8), dimension(3) :: qv2, qv3
            integer :: q, b1, b2, b3, ctr, l, nb

            nb=uc%na*3
            ! Some space
            t0 = walltime()
            if (verbosity .gt. 0) call lo_progressbar_init()

            allocate (sr%psi_3ph(dr%n_mode, dr%n_mode, dr%n_mode, qp%n_full_point))
            sr%psi_3ph = 0.0_r8

            ctr = 0
            l = 0
            do q = 1, qp%n_full_point
                ! fetch q-vectors
                qv2 = qp%ap(q)%r
                qv3 = qvec3(:, q)
                ! do the half-transform
                call pretransform_phi(fct, qv2, qv3, fh%ptf_phi)
                ! get matrix elements for all modes
                do b1 = 1, dr%n_mode !-2
                    do b2 = 1, dr%n_mode !-2
                        ! MPI division
                        l = l + 1
                        if (mod(l, mw%n) .ne. mw%r) cycle
                        fh%evp1 = 0.0_r8
                        call zgeru(nb,nb, (1.0_r8, 0.0_r8), fh%ugv2(:, b2, q), 1, fh%ugv1(:, b1), 1, fh%evp1, nb)
                        do b3 = 1, dr%n_mode
                            fh%evp2 = 0.0_r8
                            call zgeru(nb, nb*nb, (1.0_r8, 0.0_r8), fh%ugv3(:, b3, q), 1, fh%evp1, 1, fh%evp2, nb)
                            fh%evp2 = conjg(fh%evp2)
                            sr%psi_3ph(b1, b2, b3, q) = dot_product(fh%evp2, fh%ptf_phi)
                        end do
                    end do

                    if (verbosity .gt. 0) then
                        ctr = ctr + 1
                        if (lo_trueNtimes(ctr, 127, qp%n_full_point*dr%n_mode)) then
                            call lo_progressbar(' ... threephonon matrixelements', ctr, qp%n_full_point*dr%n_mode, walltime() - t0)
                        end if
                    end if
                end do
            end do
            ! sync across ranks
            call mw%allreduce('sum', sr%psi_3ph)

            if (verbosity .gt. 0) then
                t1 = walltime()
                call lo_progressbar(' ... threephonon matrixelements', qp%n_full_point*dr%n_mode, qp%n_full_point*dr%n_mode, t1 - t0)
                t0 = t1
            end if
        end block threephsc2
        call tmr%tock("three-phonon matrix elements")
    end if

    if ( allocated(egv3 )) call mem%deallocate(egv3, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    if ( allocated(qvec3)) call mem%deallocate(qvec3, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
end subroutine

!> isotope scattering strength
pure function isotope_scattering_strength(p, egv1, egv2, om1, om2) result(lambda)
    !> crystal structure
    type(lo_crystalstructure), intent(in) :: p
    !> first frequency
    real(r8), intent(in) :: om1
    !> second frequency
    real(r8), intent(in) :: om2
    !> first eigenvector
    complex(r8), dimension(:), intent(in) :: egv1
    !> second eigenvector
    complex(r8), dimension(:), intent(in) :: egv2
    !> scattering strength
    real(r8) :: lambda

    integer :: i, j
    real(r8) :: f0, f1
    complex(r8), dimension(3) :: cv0, cv1

    f1 = 0.0_r8
    do i = 1, p%na
        cv0 = egv1((i - 1)*3 + 1:(i*3))
        cv1 = egv2((i - 1)*3 + 1:(i*3))
        f0 = 0.0_r8
        do j = 1, 3
            f0 = f0 + abs(conjg(cv0(j))*cv1(j))
        end do
        f0 = f0**2
        f1 = f1 + f0*p%isotope(i)%disorderparameter * p%mass(i)**2
    end do
    lambda = f1*om1**2 * om2**2
end function

!> pre-transform to get half of the matrix element
subroutine pretransform_phi(fct, q2, q3, ptf)
    !> third order forceconstant
    type(lo_forceconstant_thirdorder), intent(in) :: fct
    !> q-vectors
    real(r8), dimension(3), intent(in) :: q2, q3
    !> flattened, pretransformed matrix element
    complex(r8), dimension(:), intent(out) :: ptf

    integer :: i, j, k, l

    complex(r8) :: expiqr
    real(r8), dimension(3) :: rv2, rv3
    real(r8) :: iqr
    integer :: a1, a2, a3, ia, ib, ic, t, nb

    nb = fct%na*3
    ptf = 0.0_r8
    do a1 = 1, fct%na
    do t = 1, fct%atom(a1)%n
        a2 = fct%atom(a1)%triplet(t)%i2
        a3 = fct%atom(a1)%triplet(t)%i3

        rv2 = fct%atom(a1)%triplet(t)%lv2
        rv3 = fct%atom(a1)%triplet(t)%lv3

        iqr = dot_product(q2, rv2) + dot_product(q3, rv3)
        iqr = -iqr*lo_twopi
        expiqr = cmplx(cos(iqr), sin(iqr), r8)
        do i = 1, 3
        do j = 1, 3
        do k = 1, 3
            ia = (a1 - 1)*3 + i
            ib = (a2 - 1)*3 + j
            ic = (a3 - 1)*3 + k
            ! Now for the grand flattening scheme, consistent with the zgeru operations above.
            l = (ia - 1)*nb*nb + (ib - 1)*nb + ic
            ptf(l) = ptf(l) + fct%atom(a1)%triplet(t)%m(i, j, k)*expiqr
        end do
        end do
        end do
    end do
    end do
end subroutine

end submodule
