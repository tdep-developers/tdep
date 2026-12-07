module lo_nbody_kinematics
use konstanter, only: r8, i8, lo_iou, lo_sqtol, lo_twopi, lo_pi, lo_tol, lo_huge, lo_hugeint, lo_freqtol, lo_imag, lo_degenvector, lo_status, &
                      lo_frequency_Hartree_to_THz, lo_exitcode_symmetry, lo_exitcode_param, lo_kappa_au_to_SI, lo_kb_hartree, &
                      lo_A_to_bohr, lo_frequency_THz_to_Hartree
use gottochblandat, only: walltime, lo_progressbar_init, lo_progressbar, lo_lorentz, lo_trapezoid_integration, &
                          lo_linear_interpolation, lo_trueNtimes, lo_gauss, tochar, lo_planck, lo_linspace, &
                          lo_put_function_on_new_axis, lo_looptimer, lo_chop, lo_mean, lo_sqnorm, lo_outerproduct, &
                          lo_harmonic_oscillator_cv, open_file, lo_flattentensor, lo_unflatten_2tensor, &
                          lo_clean_fractional_coordinates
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
use lo_polariton_dispersion_relations, only: lo_polariton_dispersions,lo_polariton_qpoint
use lo_phonon_bandstructure_on_path, only: lo_phonon_bandstructure
use type_phonon_dos, only: lo_phonon_dos
use hdf5_wrappers, only: lo_hdf5_helper
use fftw_wrappers, only: lo_convolution, lo_fft, lo_ifft, lo_abcd_convolution

use options, only: lo_opts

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
use lo_quasiparticle_matrix_elements, only: lo_quasiparticle_matrix_element_helper,PARTICLE_TYPE_PHONON,PARTICLE_TYPE_POLARITON

! use type_blas_lapack_wrappers, only: lo_gemm

implicit none
private
public :: lo_imaginary_threebody_selfenergy
public :: lo_imaginary_isotope_selfenergy

real(r8), parameter :: threebody_prefactor=lo_pi/2.0_r8
real(r8), parameter :: isotope_prefactor=lo_pi

contains

!> Sorts out the three-phonon self-energy
subroutine lo_imaginary_threebody_selfenergy(sr,qp,&
    integration_type,temperature,diagonal,smearing_prefactor,&
    energy_axis,&
    diagonal_im_selfenergy,nondiagonal_im_selfenergy,&
    mw,tmr,mem,verbosity)
    !> scattering rates
    type(lo_quasiparticle_matrix_element_helper), intent(in) :: sr
    !> q-point mesh
    class(lo_qpoint_mesh), intent(in) :: qp
    !> integration type
    integer, intent(in) :: integration_type
    !> temperature
    real(r8), intent(in) :: temperature
    !> do we want only the diagonal part
    logical, intent(in) :: diagonal
    !> prefactor for eventual smearing
    real(r8), intent(in) :: smearing_prefactor
    !> energy axis
    real(r8), dimension(:), intent(in) :: energy_axis
    !> diagonal self-energy
    real(r8), dimension(:,:), intent(out) :: diagonal_im_selfenergy
    !> non-diagonal self-energy
    real(r8), dimension(:,:,:), intent(out) :: nondiagonal_im_selfenergy
    !> mpi helper
    type(lo_mpi_helper), intent(inout) :: mw
    !> timer
    type(lo_timer), intent(inout) :: tmr
    !> memory helper
    type(lo_mem_helper), intent(inout) :: mem
    !> talk a lot?
    integer, intent(in) :: verbosity

    call tmr%tick()

    ! Send along to the appropriate routine
    select case(integration_type)
    case(1,2)
        call gaussian_diagonal_selfenergy(sr, qp, temperature, smearing_prefactor, integration_type, energy_axis, diagonal_im_selfenergy, mw, mem, verbosity)
    case default
        call lo_stop_gracefully(['Unknown integration type'],lo_exitcode_param,__FILE__,__LINE__)
    end select

    call tmr%tock('imaginary three-body self-energy')
end subroutine

!> get the isotope self-energy
subroutine lo_imaginary_isotope_selfenergy(sr,qp,smearing_prefactor,integration_type, energy_axis, isotope_im_selfenergy, mw, tmr, mem, verbosity)
    !> scattering rates
    type(lo_quasiparticle_matrix_element_helper), intent(in) :: sr
    !> qpoint mesh
    class(lo_qpoint_mesh), intent(in) :: qp
    !> smearing prefactor
    real(r8), intent(in) :: smearing_prefactor
    !> integration type
    integer, intent(in) :: integration_type
    !> energy axis
    real(r8), dimension(:), intent(in) :: energy_axis
    !> self-energy
    real(r8), dimension(:,:), intent(inout) :: isotope_im_selfenergy
    !> MPI helper
    type(lo_mpi_helper), intent(inout) :: mw
    !> timer
    type(lo_timer), intent(inout) :: tmr
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem
    !> talk a lot?
    integer, intent(in) :: verbosity

    call tmr%tick()

    ! Send along to the appropriate routine
    select case(integration_type)
    case(1,2)
    gaussianint: block

        real(r8), dimension(:), allocatable :: buf, sigma
        real(r8), dimension(3) :: v0
        real(r8) :: prefactor, invf, t0
        integer :: q, b1, b2, i, ii, jj, ctr, n_energy, n_mode

        n_energy=size(energy_axis)
        n_mode=size(sr%omega1)
        ! Some constants
        t0 = walltime()
        invf = n_energy/energy_axis(n_energy)
        ! Some space
        call mem%allocate(sigma, n_mode, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

        if (verbosity .gt. 0) call lo_progressbar_init()
        ! start integrating
        ctr = 0
        isotope_im_selfenergy = 0.0_r8
        if (sr%atgamma) then
            ! do q = 1, qp%n_irr_point
            ! do b1 = 1, dr%n_mode
            !     ! MPI thing
            !     ctr = ctr + 1
            !     if (mod(ctr, mw%n) .ne. mw%r) cycle
            !     ! Get the smearing parameter, if adaptive
            !     select case (se%integrationtype)
            !     case (1)
            !         do b2 = 1, dr%n_mode
            !             sigma(b2) = dr%default_smearing(b2)*se%smearing_prefactor
            !         end do
            !     case (2)
            !         do b2 = 1, dr%n_mode
            !             v0 = dr%iq(q)%vel(:, b2)
            !             sigma(b2) = qp%smearingparameter(v0, dr%default_smearing(b2), se%smearing_prefactor)
            !         end do
            !     end select
            !     ! Get the prefactor
            !     prefactor = isotope_prefactor*qp%ip(q)%integration_weight

            !     ! sum things up
            !     do b2 = 1, dr%n_mode
            !         ! Add it to the self-energy
            !         ii = max(floor((dr%iq(q)%omega(b2) - 4*sigma(b2))*invf), 1)
            !         jj = min(ceiling((dr%iq(q)%omega(b2) + 4*sigma(b2))*invf), se%n_energy)
            !         do i = ii, jj
            !             se%im_iso(i, b1) = se%im_iso(i, b1) + prefactor*lo_gauss(se%energy_axis(i), dr%iq(q)%omega(b2), sigma(b2))*sr%psi_iso(b1, b2, q)
            !         end do
            !     end do

            !     ! Report?
            !     if (verbosity .gt. 0) then
            !         if (lo_trueNtimes(ctr, 127, qp%n_full_point*dr%n_mode)) call lo_progressbar(' ... isotope imaginary selfenergy', ctr, dr%n_mode*qp%n_irr_point)
            !     end if
            ! end do
            ! end do
        else
            do q = 1, qp%n_full_point
            do b1 = 1, n_mode
                ! MPI thing
                ctr = ctr + 1
                if (mod(ctr, mw%n) .ne. mw%r) cycle
                ! Get the smearing parameter, if adaptive
                select case (integration_type)
                case (1)
                    sigma=smearing_prefactor*lo_frequency_THz_to_Hartree
                case (2)
                    do b2 = 1, n_mode
                        v0 = sr%vel2(:,b2,q)
                        sigma(b2) = qp%smearingparameter(v0, sr%default_smearing(b2), smearing_prefactor)
                    end do
                end select
                ! Get the prefactor
                prefactor = isotope_prefactor*qp%ap(q)%integration_weight

                ! sum things up
                do b2 = 1, n_mode
                    ! Add it to the self-energy
                    ii = max(floor((sr%omega2(b2,q) - 4*sigma(b2))*invf), 1)
                    jj = min(ceiling((sr%omega2(b2,q) + 4*sigma(b2))*invf), n_energy)
                    do i = ii, jj
                        isotope_im_selfenergy(i, b1) = isotope_im_selfenergy(i, b1) + &
                        prefactor*lo_gauss(energy_axis(i), sr%omega2(b2,q), sigma(b2))*&
                        sr%psi_iso(b1, b2, q)
                    end do
                end do

                ! Report?
                if (verbosity .gt. 0) then
                    if (lo_trueNtimes(ctr, 127, qp%n_full_point*n_mode)) call lo_progressbar(' ... isotope imaginary selfenergy', ctr, n_mode*qp%n_full_point)
                end if
            end do
            end do
        end if
        ! Sum it up
        call mw%allreduce('sum', isotope_im_selfenergy)

        ! Some sanity checks, to be on the safe side. Has to be positive.
        isotope_im_selfenergy = max(isotope_im_selfenergy, 0.0_r8)
        ! zero at zero
        isotope_im_selfenergy(1, :) = 0.0_r8
        ! zero at the end
        isotope_im_selfenergy(n_energy, :) = 0.0_r8

        ! Make sure it's reasonable degenerate
        call ensure_degeneracy(sr%omega1,isotope_im_selfenergy,lo_freqtol)

        call mem%deallocate(sigma, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
        if (verbosity .gt. 0) call lo_progressbar(' ... isotope imaginary selfenergy', n_mode*qp%n_full_point, n_mode*qp%n_full_point, walltime() - t0)


    end block gaussianint
    case default
        call lo_stop_gracefully(['Unknown integration type'],lo_exitcode_param,__FILE__,__LINE__)
    end select

    call tmr%tock('imaginary isotope self-energy')
end subroutine

!> get the diagonal three-body self-energy
subroutine gaussian_diagonal_selfenergy(sr,qp,temperature,smearing_prefactor,integration_type, energy_axis, diagonal_im_selfenergy, mw, mem, verbosity)
    !> scattering rates
    type(lo_quasiparticle_matrix_element_helper), intent(in) :: sr
    !> qpoint mesh
    class(lo_qpoint_mesh), intent(in) :: qp
    !> temperature
    real(r8), intent(in) :: temperature
    !> smearing prefactor
    real(r8), intent(in) :: smearing_prefactor
    !> integration type
    integer, intent(in) :: integration_type
    !> energy axis
    real(r8), dimension(:), intent(in) :: energy_axis
    !> self-energy
    real(r8), dimension(:,:), intent(inout) :: diagonal_im_selfenergy
    !> MPI helper
    type(lo_mpi_helper), intent(inout) :: mw
    !> memory tracker
    type(lo_mem_helper), intent(inout) :: mem
    !> talk a lot?
    integer, intent(in) :: verbosity

    real(r8), dimension(:), allocatable :: buf
    real(r8) :: psisquare, psisq23, psisq32
    real(r8) :: sigma, om1, om2, om3, invf, s2, s3
    real(r8) :: plf1, plf2, t0, pref
    integer :: q, ctr, i, ii, jj, b1, b2, b3, ilo, ihi
    integer :: n_energy, n_mode

    t0=walltime()
    n_mode=size(sr%omega1)
    n_energy=size(energy_axis)
    invf = real(n_energy,r8)/energy_axis(n_energy)

    ctr = 0
    diagonal_im_selfenergy = 0.0_r8
    call mem%allocate(buf, n_energy, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)
    buf = 0.0_r8

    if (verbosity .gt. 0) call lo_progressbar_init()

    if (sr%atgamma) then
        ! ! If we are doing the Gamma-point, we can use symmetry
        ! qloopirr: do q = 1, qp%n_irr_point
        !     do b1 = 1, dr%n_mode
        !         ! Make it parallel
        !         ctr = ctr + 1
        !         if (mod(ctr, mw%n) .ne. mw%r) cycle

        !         ! Prefactor for this q-point
        !         pref = threephonon_prefactor*qp%ip(q)%integration_weight
        !         ! Slightly smarter version that should be a little faster.
        !         do b2 = 1, dr%n_mode
        !         do b3 = b2, dr%n_mode
        !             ! reset buffer
        !             buf = 0.0_r8
        !             ilo = lo_hugeint
        !             ihi = -lo_hugeint
        !             ! Get the smearing parameter, in case it's adaptive
        !             select case (se%integrationtype)
        !             case (1)
        !                 !sigma=(dr%default_smearing(b2)+dr%default_smearing(b3))*0.5_r8*se%smearing_prefactor
        !                 s2 = dr%default_smearing(b2)
        !                 s3 = dr%default_smearing(b3)
        !                 sigma = sqrt(s2**2 + s3**2)
        !             case (2)
        !                 s2 = qp%adaptive_sigma(qp%ip(q)%radius, dr%iq(q)%vel(:, b2), dr%default_smearing(b2), se%smearing_prefactor)
        !                 s3 = qp%adaptive_sigma(qp%ip(q)%radius, dr%iq(q)%vel(:, b3), dr%default_smearing(b3), se%smearing_prefactor)
        !                 sigma = sqrt(s2**2 + s3**2)
        !                 !v0=dr%iq(q)%vel(:,b2)
        !                 !v1=dr%iq(q)%vel(:,b3)
        !                 !sigma=qp%smearingparameter(v0-v1,(dr%default_smearing(b2)+dr%default_smearing(b3))*0.5_r8,se%smearing_prefactor)
        !             end select

        !             ! fetch frequencies
        !             om1 = wp%omega(b1)
        !             om2 = dr%iq(q)%omega(b2)
        !             om3 = dr%iq(q)%omega(b3)
        !             ! Get the S-function
        !             plf1 = 1.0_r8 + lo_planck(temperature, om2) + lo_planck(temperature, om3)
        !             plf2 = lo_planck(temperature, om3) - lo_planck(temperature, om2)

        !             ! delta(bigOM-om2-om3)
        !             ii = max(floor((om2 + om3 - 4*sigma)*invf), 1)
        !             jj = min(ceiling((om2 + om3 + 4*sigma)*invf), se%n_energy)
        !             ilo = min(ilo, ii)
        !             ihi = max(ihi, jj)
        !             do i = ii, jj
        !                 buf(i) = buf(i) + plf1*lo_gauss(se%energy_axis(i), om2 + om3, sigma)
        !             end do
        !             ! delta(bigOM+om2+om3)
        !             ii = max(floor((-om2 - om3 - 4*sigma)*invf), 1)
        !             jj = min(ceiling((-om2 - om3 + 4*sigma)*invf), se%n_energy)
        !             ilo = min(ilo, ii)
        !             ihi = max(ihi, jj)
        !             do i = ii, jj
        !                 buf(i) = buf(i) - plf1*lo_gauss(se%energy_axis(i), -om2 - om3, sigma)
        !             end do
        !             ! delta(bigOM-om2+om3)
        !             ii = max(floor((om2 - om3 - 4*sigma)*invf), 1)
        !             jj = min(ceiling((om2 - om3 + 4*sigma)*invf), se%n_energy)
        !             ilo = min(ilo, ii)
        !             ihi = max(ihi, jj)
        !             do i = ii, jj
        !                 buf(i) = buf(i) + plf2*lo_gauss(se%energy_axis(i), om2 - om3, sigma)
        !             end do
        !             ! delta(bigOM+om2-om3)
        !             ii = max(floor((-om2 + om3 - 4*sigma)*invf), 1)
        !             jj = min(ceiling((-om2 + om3 + 4*sigma)*invf), se%n_energy)
        !             ilo = min(ilo, ii)
        !             ihi = max(ihi, jj)
        !             do i = ii, jj
        !                 buf(i) = buf(i) - plf2*lo_gauss(se%energy_axis(i), -om2 + om3, sigma)
        !             end do

        !             ! Increment the self-energy
        !             if (ilo .lt. ihi) then
        !                 if (b2 .eq. b3) then
        !                     psisquare = abs(sr%psi_3ph(b1, b2, b3, q)*conjg(sr%psi_3ph(b1, b2, b3, q)))*pref
        !                     se%im_3ph(ilo:ihi, b1) = se%im_3ph(ilo:ihi, b1) + buf(ilo:ihi)*psisquare
        !                 else
        !                     psisq23 = abs(sr%psi_3ph(b1, b2, b3, q)*conjg(sr%psi_3ph(b1, b2, b3, q)))*pref
        !                     psisq32 = abs(sr%psi_3ph(b1, b3, b2, q)*conjg(sr%psi_3ph(b1, b3, b2, q)))*pref
        !                     se%im_3ph(ilo:ihi, b1) = se%im_3ph(ilo:ihi, b1) + buf(ilo:ihi)*(psisq23 + psisq32)
        !                 end if
        !             end if
        !         end do
        !         end do

        !         if (verbosity .gt. 0) then
        !             if (lo_trueNtimes(ctr, 127, qp%n_irr_point*dr%n_mode)) call lo_progressbar(' ... threephonon imaginary selfenergy', ctr, dr%n_mode*qp%n_irr_point)
        !         end if
        !     end do
        ! end do qloopirr
    else
        ! If not Gamma we have to do all of it.
        qloopfull: do q = 1, qp%n_full_point
            do b1 = 1, n_mode
                ! Make it parallel
                ctr = ctr + 1
                if (mod(ctr, mw%n) .ne. mw%r) cycle

                ! Prefactor for this q-point
                pref = threebody_prefactor*qp%ap(q)%integration_weight
                ! Slightly smarter version that should be a little faster.
                do b2 = 1, n_mode
                do b3 = 1, n_mode
                    ! reset buffer
                    buf = 0.0_r8
                    ilo = lo_hugeint
                    ihi = -lo_hugeint
                    ! Get the smearing parameter, in case it's adaptive
                    select case (integration_type)
                    case (1)
                        !s2=sr%default_smearing(b2)*smearing_prefactor
                        !s3=sr%default_smearing(b3)*smearing_prefactor
                        !sigma=sqrt(s2**2 + s3**2)
                        sigma=smearing_prefactor/lo_frequency_Hartree_to_THz
                    case (2)
                        s2 = qp%adaptive_sigma(qp%ap(q)%radius, sr%vel2(:, b2, q), sr%default_smearing(b2), smearing_prefactor)
                        s3 = qp%adaptive_sigma(qp%ap(q)%radius, sr%vel3(:, b3, q), sr%default_smearing(b3), smearing_prefactor)
                        sigma = sqrt(s2**2 + s3**2)
                    end select
                    ! fetch frequencies
                    om1 = sr%omega1(b1)
                    om2 = sr%omega2(b2,q)
                    om3 = sr%omega3(b3,q)
                    ! Planck pre-factors
                    plf1 = 1.0_r8 + lo_planck(temperature, om2) + lo_planck(temperature, om3)
                    plf2 = lo_planck(temperature, om3) - lo_planck(temperature, om2)
                    ! Get the S-function thingy:

                    ! delta(bigOM-om2-om3)
                    ii = max(floor((om2 + om3 - 4*sigma)*invf), 1)
                    jj = min(ceiling((om2 + om3 + 4*sigma)*invf), n_energy)
                    ilo = min(ilo, ii)
                    ihi = max(ihi, jj)
                    do i = ii, jj
                        buf(i) = buf(i) + plf1*lo_gauss(energy_axis(i), om2 + om3, sigma)
                    end do

                    ! delta(bigOM+om2+om3)
                    ii = max(floor((-om2 - om3 - 4*sigma)*invf), 1)
                    jj = min(ceiling((-om2 - om3 + 4*sigma)*invf), n_energy)
                    ilo = min(ilo, ii)
                    ihi = max(ihi, jj)
                    do i = ii, jj
                        buf(i) = buf(i) - plf1*lo_gauss(energy_axis(i), -om2 - om3, sigma)
                    end do

                    ! delta(bigOM-om2+om3)
                    ii = max(floor((om2 - om3 - 4*sigma)*invf), 1)
                    jj = min(ceiling((om2 - om3 + 4*sigma)*invf), n_energy)
                    ilo = min(ilo, ii)
                    ihi = max(ihi, jj)
                    do i = ii, jj
                        buf(i) = buf(i) + plf2*lo_gauss(energy_axis(i), om2 - om3, sigma)
                    end do

                    ! delta(bigOM+om2-om3)
                    ii = max(floor((-om2 + om3 - 4*sigma)*invf), 1)
                    jj = min(ceiling((-om2 + om3 + 4*sigma)*invf), n_energy)
                    ilo = min(ilo, ii)
                    ihi = max(ihi, jj)
                    do i = ii, jj
                        buf(i) = buf(i) - plf2*lo_gauss(energy_axis(i), -om2 + om3, sigma)
                    end do

                    ! Increment the self-energy
                    if (ilo .lt. ihi) then
                        psisquare = abs( sr%psi_3ph(b1, b2, b3, q)*conjg(sr%psi_3ph(b1, b2, b3, q)) )*pref
                        diagonal_im_selfenergy(ilo:ihi, b1) = diagonal_im_selfenergy(ilo:ihi, b1) + buf(ilo:ihi)*psisquare
                    end if
                end do
                end do

                if (verbosity .gt. 0) then
                    if (lo_trueNtimes(ctr, 127, qp%n_full_point*n_mode)) call lo_progressbar(' ... threephonon imaginary selfenergy', ctr, n_mode*qp%n_full_point)
                end if
            end do
        end do qloopfull
    end if

    ! Sum it up
    call mw%allreduce('sum', diagonal_im_selfenergy)

    ! Some sanity checks, to be on the safe side. Has to be positive.
    diagonal_im_selfenergy = max(diagonal_im_selfenergy, 0.0_r8)
    ! zero at zero
    diagonal_im_selfenergy(1, :) = 0.0_r8
    ! zero at the end
    diagonal_im_selfenergy(n_energy, :) = 0.0_r8

    ! Make sure it's reasonable degenerate
    call ensure_degeneracy(sr%omega1,diagonal_im_selfenergy,lo_freqtol)

    ! And cleanup
    call mem%deallocate(buf, persistent=.false., scalable=.false., file=__FILE__, line=__LINE__)

    if (verbosity .gt. 0) call lo_progressbar(' ... threephonon imaginary selfenergy', n_mode*qp%n_full_point, n_mode*qp%n_full_point, walltime() - t0)

end subroutine

end module
