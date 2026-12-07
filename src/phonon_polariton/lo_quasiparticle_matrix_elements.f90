module lo_quasiparticle_matrix_elements
use konstanter, only: r8, lo_iou, lo_freqtol, lo_twopi, lo_sqtol, lo_exitcode_param, lo_hugeint
use gottochblandat, only: tochar, walltime, lo_trueNtimes, lo_progressbar_init, lo_progressbar, lo_sqnorm, &
    lo_clean_fractional_coordinates,lo_invert3x3matrix, lo_chop
use mpi_wrappers, only: lo_mpi_helper, lo_stop_gracefully
use lo_memtracker, only: lo_mem_helper
use lo_timetracker, only: lo_timer
use type_crystalstructure, only: lo_crystalstructure
use type_forceconstant_secondorder, only: lo_forceconstant_secondorder
use type_forceconstant_thirdorder, only: lo_forceconstant_thirdorder
use type_forceconstant_fourthorder, only: lo_forceconstant_fourthorder
use type_qpointmesh, only: lo_qpoint_mesh, lo_qpoint, lo_fft_mesh, lo_get_small_group_of_qpoint
use type_phonon_dispersions, only: lo_phonon_dispersions, lo_phonon_dispersions_qpoint
use lineshape_helper, only: index_on_grid
use lo_polariton_dispersion_relations, only: lo_polariton_dispersions,lo_polariton_qpoint, lo_photon_qpoint
use lo_dielectric_interaction, only: lo_dielectric_tensor
implicit none

private
public :: lo_quasiparticle_matrix_element_helper
public :: PARTICLE_TYPE_PHONON,PARTICLE_TYPE_POLARITON

integer, parameter :: PARTICLE_TYPE_PHONON=1
integer, parameter :: PARTICLE_TYPE_POLARITON=2

!> helper array to sort out quasiparticle energies/matrix elements
type lo_quasiparticle_matrix_element_helper
    !> what kind of quasiparticles are we dealing with?
    integer :: particle_type=-lo_hugeint
    !> frequency at q
    real(r8), dimension(:), allocatable :: omega1
    !> frequency at q'
    real(r8), dimension(:, :), allocatable :: omega2
    !> frequency at q''
    real(r8), dimension(:, :), allocatable :: omega3
    !> group velocity at q
    real(r8), dimension(:, :), allocatable :: vel1
    !> group velocity at q'
    real(r8), dimension(:, :, :), allocatable :: vel2
    !> group velocity at q''
    real(r8), dimension(:, :, :), allocatable :: vel3
    !> default smearing parameters
    real(r8), dimension(:), allocatable :: default_smearing
    !> three-phonon matrix elements, not squared (mode1,mode2,mode3,q)
    complex(r8), dimension(:, :, :, :), allocatable :: psi_3ph
    !> isotope matrix elements (mode1,mode2,q)
    real(r8), dimension(:, :, :), allocatable :: psi_iso
    !> make a note if q1 is gamma
    logical :: atgamma = .false.
    !> q-vectors are needed for evaluation of spectral functions
    real(r8), dimension(:, :), allocatable :: qvec3
    !> eigenvector at the third mode might occasionally be needed!
    !complex(r8), dimension(:, :, :), allocatable :: egv3
    contains
        !> calculate matrix elements from polariton dispersions
        procedure :: generate_polariton
        !procedure :: generate_phonon
        !> destroy
        procedure :: destroy=>destroy_polariton_matrix_elements
end type

interface
    module subroutine generate_polariton(sr, qpoint, polariton, qp, dr, uc, fc, fct, &
        isoscatter, threephononscatter, eigenvectors, closedgrid, integration_type,&
        tmr, mw, mem, verbosity)
        class(lo_quasiparticle_matrix_element_helper), intent(out) :: sr
        type(lo_qpoint) :: qpoint
        type(lo_polariton_qpoint), intent(in) :: polariton
        class(lo_qpoint_mesh), intent(in) :: qp
        type(lo_polariton_dispersions), intent(in) :: dr
        type(lo_crystalstructure), intent(in) :: uc
        type(lo_forceconstant_secondorder), intent(inout) :: fc
        type(lo_forceconstant_thirdorder), intent(in) :: fct
        logical, intent(in) :: isoscatter, threephononscatter, eigenvectors, closedgrid
        integer, intent(in) :: integration_type
        type(lo_timer), intent(inout) :: tmr
        type(lo_mpi_helper), intent(inout) :: mw
        type(lo_mem_helper), intent(inout) :: mem
        integer, intent(in) :: verbosity
    end subroutine
end interface
! interface
!     module subroutine generate_phonon(sr, qpoint, phonon, qp, dr, uc, fc, fct, &
!         isoscatter, threephononscatter, eigenvectors, closedgrid, integration_type,&
!         tmr, mw, mem, verbosity)
!         class(lo_quasiparticle_matrix_element_helper), intent(out) :: sr
!         type(lo_qpoint) :: qpoint
!         type(lo_phonon_dispersions_qpoint), intent(in) :: phonon
!         class(lo_qpoint_mesh), intent(in) :: qp
!         type(lo_phonon_dispersions), intent(in) :: dr
!         type(lo_crystalstructure), intent(in) :: uc
!         type(lo_forceconstant_secondorder), intent(inout) :: fc
!         type(lo_forceconstant_thirdorder), intent(in) :: fct
!         logical, intent(in) :: isoscatter, threephononscatter, eigenvectors, closedgrid
!         integer, intent(in) :: integration_type
!         type(lo_timer), intent(inout) :: tmr
!         type(lo_mpi_helper), intent(inout) :: mw
!         type(lo_mem_helper), intent(inout) :: mem
!         integer, intent(in) :: verbosity
!     end subroutine
! end interface

contains

!> kill everything
subroutine destroy_polariton_matrix_elements(sr)
    !> matrix elements
    class(lo_quasiparticle_matrix_element_helper), intent(inout) :: sr

    ! what kind of quasiparticles are we dealing with?
    sr%particle_type=-lo_hugeint
    sr%atgamma = .false.
    if ( allocated(sr%omega1          ) ) deallocate(sr%omega1          )
    if ( allocated(sr%omega2          ) ) deallocate(sr%omega2          )
    if ( allocated(sr%omega3          ) ) deallocate(sr%omega3          )
    if ( allocated(sr%vel1            ) ) deallocate(sr%vel1            )
    if ( allocated(sr%vel2            ) ) deallocate(sr%vel2            )
    if ( allocated(sr%vel3            ) ) deallocate(sr%vel3            )
    if ( allocated(sr%default_smearing) ) deallocate(sr%default_smearing)
    if ( allocated(sr%psi_3ph         ) ) deallocate(sr%psi_3ph         )
    if ( allocated(sr%psi_iso         ) ) deallocate(sr%psi_iso         )
    if ( allocated(sr%qvec3           ) ) deallocate(sr%qvec3           )
end subroutine

end module
