program project_sleepy_rhino
use konstanter, only: r8, lo_exitcode_param, lo_pi, lo_iou, lo_sqtol, lo_frequency_THz_to_Hartree, lo_freqtol
use type_crystalstructure, only: lo_crystalstructure
use type_forceconstant_secondorder, only: lo_forceconstant_secondorder
use type_forceconstant_thirdorder, only: lo_forceconstant_thirdorder
use type_forceconstant_fourthorder, only: lo_forceconstant_fourthorder
use lo_dielectric_interaction, only: lo_dielectric_tensor
use type_qpointmesh, only: lo_qpoint_mesh, lo_generate_qmesh, lo_read_qmesh_from_file, lo_get_small_group_of_qpoint, lo_qpoint
use type_phonon_dispersions, only: lo_phonon_dispersions,lo_phonon_dispersions_qpoint
use type_phonon_dos, only: lo_phonon_dos
use gottochblandat, only: open_file, walltime, lo_chop, lo_points_on_sphere, tochar, lo_linspace
use mpi_wrappers, only: lo_mpi_helper, lo_stop_gracefully
use lo_memtracker, only: lo_mem_helper
use lo_timetracker, only: lo_timer

use options, only: lo_opts
use io, only: write_polariton_lineshape_to_hdf5
use lineshape_helper, only: lo_spectralfunction_helper
use lo_polariton_dispersion_relations, only: lo_set_polariton_scale,lo_polariton_dispersions,lo_polariton_qpoint,lo_photon_qpoint
use lo_polariton_bandstructure_on_path, only: lo_polariton_bandstructure
use polariton_selfenergy, only: lo_polariton_greensfunction
use spectralfunction_along_path, only: create_polariton_spectral_function_along_path
use lo_polariton_dos, only: lo_calculate_polariton_dos,lo_calculate_anharmonic_polariton_dos
use lo_dielectric, only: lo_dielectric_response
use lo_polariton_hyperbolic, only: create_polariton_hyperbolic_spectral_function
use lo_polariton_selfenergy, only: lo_polariton_gf
use lo_interpolate_polariton, only: interpolate_to_path,interpolate_hyperbolic
use lo_phonon_selfenergy, only: lo_phonon_gf

implicit none
type(lo_opts) :: opts
type(lo_mpi_helper) :: mw
type(lo_mem_helper) :: mem
type(lo_timer) :: tmr_init, tmr_calc

type(lo_crystalstructure) :: uc
type(lo_forceconstant_secondorder) :: fc
type(lo_forceconstant_thirdorder) :: fct
type(lo_forceconstant_fourthorder) :: fcf
type(lo_dielectric_tensor) :: di
type(lo_phonon_dispersions) :: dr
type(lo_polariton_dispersions) :: pdr
type(lo_polariton_gf) :: gf
class(lo_qpoint_mesh), allocatable :: qp
type(lo_phonon_gf) :: pgf

real(r8) :: timer_init, timer_total

timer_total = walltime()
timer_init = walltime()

! Read information from file and work out the heuristics.
init: block
    integer :: i

    ! Start memory tracker
    call mem%init()
    ! Init MPI!
    call mw%init()
    ! Start the initialization timer
    call tmr_init%start()
    ! some options
    call opts%parse()
    ! only be verbose on the first rank
    if (.not. mw%talk) opts%verbosity = -100

    ! Read structure
    call uc%readfromfile('infile.ucposcar')
    call uc%classify('wedge', timereversal=.true.)
    if (mw%talk) write (*, *) '... using ', tochar(mw%n), ' MPI ranks'
    if (mw%talk) write (*, *) '... read structure'
    if (opts%readiso) then
        if (mw%talk) write (*, *) '... reading isotope distribution from file'
        call uc%readisotopefromfile()
    end if

    ! Read forceconstants
    call fc%readfromfile(uc, 'infile.forceconstant', mem, opts%verbosity)
    if (mw%talk) write (*, *) '... read second order forceconstant'
    if (opts%thirdorder) then
        call fct%readfromfile(uc, 'infile.forceconstant_thirdorder')
        if (mw%talk) write (*, *) '... read third order forceconstant'
    end if
    if (opts%fourthorder) then
        call fcf%readfromfile(uc, 'infile.forceconstant_fourthorder')
        if (mw%talk) write (*, *) '... read fourth order forceconstant'
    end if
    if (opts%dielectric) then
        call di%readfromfile(uc, 'infile.dielectric_interaction')
        if (mw%talk) write (*, *) '... read dielectric interactions'
    end if
    call tmr_init%tock('read input files')

    ! We might be in the relatively bizarre situation that we are dealing
    ! with a nominally non-polar material. Then we can end up in rather
    ! strange situations, but it's all fine.
    if ( fc%polar .eqv. .false. ) then
        if ( opts%dielectric ) then
            ! For claritys sake, make a note that we have the dielectric constant at least.
            fc%loto%eps=di%eps_inf
        else
            call lo_stop_gracefully(['We have no information regarding dielectric properties, can not continue.'],lo_exitcode_param,__FILE__,__LINE__)
        endif
    endif

    ! Get a q-point mesh
    if (opts%readqmesh) then
        call lo_read_qmesh_from_file(qp, uc, 'infile.qgrid.hdf5', mem, verbosity=opts%verbosity)
    else
        select case (opts%meshtype)
        case (1)
            call lo_generate_qmesh(qp, uc, opts%qgrid, 'monkhorst', timereversal=opts%timereversal, headrankonly=.false., mw=mw, mem=mem, verbosity=opts%verbosity, nosym=opts%nosym)
        case (2)
            call lo_generate_qmesh(qp, uc, opts%qgrid, 'fft', timereversal=opts%timereversal, headrankonly=.false., mw=mw, mem=mem, verbosity=opts%verbosity)
        case (3)
            call lo_generate_qmesh(qp, uc, opts%qgrid, 'wedge', timereversal=opts%timereversal, headrankonly=.false., mw=mw, mem=mem, verbosity=opts%verbosity)
        case default
            call lo_stop_gracefully(['Unknown mesh type'], lo_exitcode_param, __FILE__, __LINE__, mw%comm)
        end select
    end if

    call tmr_init%tock('generated q-mesh')

    ! Phonon dispersions for everyone!
    call dr%generate(qp, fc, uc, mw=mw, mem=mem, verbosity=opts%verbosity)
    if (mw%talk) write (*, *) '... got the full phonon dispersion relations'
    call tmr_init%tock('harmonic phonon dispersions')
    timer_init = walltime() - timer_init

    ! Polariton dispersions for everyone, at all q!
    call lo_set_polariton_scale(fc,uc,mem)
    call pdr%generate(qp, fc, uc, mw=mw, mem=mem, verbosity=opts%verbosity)
    if (mw%talk) write (*, *) '... got the full polariton dispersion relations'
    call tmr_init%tock('harmonic polariton dispersions')

    ! Copy the default smearing from the phonon part
    do i=1,size(dr%default_smearing)
        pdr%default_smearing(i)=dr%default_smearing(i)
    enddo

    ! Now I can decide what the maximum frequency on the self-energy
    ! axis will be. This is quite a generous margin.
    opts%maxf = 2*(dr%omega_max*1.1 + maxval(dr%default_smearing)*3)

    call tmr_init%stop()

    call tmr_init%dump(mw, 'Initialization timings:')
    call mem%assertzero(__FILE__,__LINE__,mw%comm)
end block init

! Create self-energy at the zone center?
zonecenter: block
    type(lo_qpoint) :: qpoint
    type(lo_phonon_dispersions_qpoint) :: phonon
    type(lo_photon_qpoint) :: photon
    type(lo_polariton_qpoint) :: polariton
    complex(r8), dimension(3) :: cv0
    real(r8), dimension(:,:), allocatable :: Zmode,Wmode
    real(r8), dimension(3) :: qin
    real(r8) :: f0
    integer :: imode,iatom

    ! Start the calculation timer
    call tmr_calc%start()

    if (mw%talk) then
        write (*, *) ''
        write (*, *) 'Calculating self-energy at the zone center'
        opts%verbosity = opts%verbosity + 1
    end if

    ! Q-point is gamma?
    qpoint%r = 0.0_r8
    call lo_get_small_group_of_qpoint(qpoint, uc)

    ! From what direction are we approaching Gamma?
    qin = opts%q_in
    !qin = matmul(uc%latticevectors,qin)
    !qin = matmul(uc%reciprocal_latticevectors,qin)
    !qin = [0.2_r8,0.5_r8,0.7_r8]
    if ( norm2(qin) .lt. lo_sqtol) then
        call lo_stop_gracefully(['Q-direction needs to be specified!'], lo_exitcode_param, __FILE__, __LINE__, mw%comm)
    else
        ! Define the Cartesian probing q-direction
        qin = qin/norm2(qin)
    end if

    ! Get non-interacting quasiparticles at this q-point
    call phonon%generate(fc, uc, mem, qpoint, qdirection=qin)
    call photon%generate(uc, fc, qpoint)
    call polariton%generate(phonon, photon, uc, fc, mem, qpoint, qdirection=qin)

    ! Dump phonon and polariton mode charges?
    allocate(zmode(3,uc%na*3))
    zmode=0.0_r8
    do imode=1,uc%na*3
        do iatom=1,uc%na
            cv0=phonon%egv( (iatom-1)*3+1:iatom*3,imode )
            cv0=matmul(fc%loto%born_effective_charges(:,:,iatom),cv0)
            if ( phonon%omega(imode) .gt. lo_freqtol ) then
                f0=uc%invsqrtmass(iatom)/sqrt(2.0_r8*phonon%omega(imode))
            else
                f0=0.0_r8
            endif
            zmode(:,imode)=zmode(:,imode) + f0*real(cv0,r8)
        enddo
    enddo
    allocate(wmode(3,uc%na*3+2))
    wmode=0.0_r8
    do imode=1,uc%na*3+2
        do iatom=1,uc%na
            cv0=polariton%theta((iatom-1)*3+1:iatom*3,imode )
            !cv0=polariton%V((iatom-1)*3+1:iatom*3,imode )
            cv0=matmul(fc%loto%born_effective_charges(:,:,iatom),cv0)
            !if ( phonon%omega(imode) .gt. lo_freqtol ) then
            !    f0=uc%invsqrtmass(iatom)/sqrt(2.0_r8*phonon%omega(imode))
            !else
            !    f0=0.0_r8
            !endif
            wmode(:,imode)=wmode(:,imode) + real(cv0,r8)
        enddo
    enddo

    do imode=1,uc%na*3
        write(*,"(1X,I3,6(1X,F14.5))") imode,wmode(:,imode),zmode(:,imode)
    enddo
    do imode=uc%na*3+1,uc%na*3+2
        write(*,"(1X,I3,3(1X,F14.5))") imode,wmode(:,imode)
    enddo



    ! Get the bare phonon self-energy?
    call pgf%generate(qpoint,qin,phonon,uc,fc,fct,fcf,qp,dr,opts,tmr_calc,mw,mem,opts%verbosity+1)

    ! Initialize the self-energy
    !call gf%init(opts,qpoint,polariton,uc,fc,fct,fcf,qp,pdr,tmr_calc,mw,mem,opts%verbosity+1)
end block zonecenter

interpolatedpath: block
    type(lo_polariton_bandstructure) :: pbs

    ! Create polariton bandstructure on path?
    call pbs%generate(uc, fc, timereversal=opts%timereversal, mw=mw, mem=mem, verbosity=opts%verbosity, npts=opts%nq_on_path, readpathfromfile=opts%readpathfromfile, stride=opts%stride)

    ! Interpolate to path
    call interpolate_to_path(gf,uc,pgf,pbs,mw)

    ! Dump this
    if (mw%talk) then
        write (*, *) '... writing output'
        call pbs%write_to_hdf5(uc, opts%enhet, 'outfile.polariton_dispersion_relations.hdf5', mem)

        call pbs%write_spectral_function_to_hdf5(opts%enhet, 'outfile.polariton_interp_sqe.hdf5')
    end if
end block interpolatedpath

if ( mw%talk ) write(*,*) 'Done here! ',__FILE__,__LINE__


hyperbolicthings: block
    real(r8), dimension(:), allocatable :: isoenergy
    integer :: n_energy,n_pts,u,i

    u=open_file('in','infile.isoenergies')
        read(u,*) n_energy,n_pts
        allocate(isoenergy(n_energy))
        do i=1,n_energy
            read(u,*) isoenergy(i)
        enddo
    close(u)

    !allocate(isoenergy(12))
    !isoenergy=0.0_r8
    !call lo_linspace(1.0_r8,23.0_r8,isoenergy)
    isoenergy=isoenergy*lo_frequency_THz_to_Hartree

    call interpolate_hyperbolic(uc,pgf,fc,isoenergy,n_pts,mw,mem)

end block hyperbolicthings

if ( mw%talk ) write(*,*) 'Done here! ',__FILE__,__LINE__
call mw%destroy()
stop

! Hyperbolic-ish dispersions?
if ( opts%hyperbolic ) then
hyperbolicdispersions: block

    call tmr_calc%start()
    call create_polariton_hyperbolic_spectral_function(uc, fc, fct, fcf, di, qp, dr, pdr, opts, tmr_calc, mw, mem)
    call tmr_calc%stop()

    ! if ( mw%talk ) write(*,*) 'Done here',__FILE__,__LINE__
    ! call mw%destroy()
    ! stop
end block hyperbolicdispersions
endif

! Calculate the self-energy at a single q-point
if ( opts%oneqpoint) then
singleq: block
    type(lo_qpoint) :: qpoint
    type(lo_phonon_dispersions_qpoint) :: phonon
    type(lo_photon_qpoint) :: photon
    type(lo_polariton_qpoint) :: polariton
    type(lo_polariton_greensfunction) :: gf
    type(lo_spectralfunction_helper) :: isf
    type(lo_dielectric_response) :: dir
    real(r8), dimension(3) :: v0,qin
    real(r8) :: f0

    ! Start the calculation timer
    call tmr_calc%start()

    if (mw%talk) then
        write (*, *) ''
        write (*, *) 'Calculating lineshapes for a single q-point'
        opts%verbosity = opts%verbosity + 1
    end if

    ! coordinates for the single qpoint
    if (trim(opts%highsymmetrypoint) .ne. 'none') then
        v0 = uc%coordinate_from_high_symmetry_point_label(opts%highsymmetrypoint)
    else
        v0 = uc%fractional_to_cartesian(opts%qpoint, reciprocal=.true.)
    end if
    qpoint%r = lo_chop(v0, lo_sqtol)
    call lo_get_small_group_of_qpoint(qpoint, uc)

    ! From what direction are we approaching Gamma?
    qin = opts%q_in
    f0 = norm2(qin)
    if (f0 .lt. lo_sqtol) then
        call lo_stop_gracefully(['Q-direction needs to be specified!'], lo_exitcode_param, __FILE__, __LINE__, mw%comm)
    else
        ! Define the Cartesian probing q-direction
        qin = qin/f0
    end if

    ! Get non-interacting quasiparticles at this q-point
    call phonon%generate(fc, uc, mem, qpoint, qdirection=qin)
    call photon%generate(uc, fc, qpoint)
    call polariton%generate(phonon, photon, uc, fc, mem, qpoint, qdirection=qin)

    ! Initialize the self-energy
    call gf%init(uc,opts,opts%verbosity+1)

    ! Pre-calculate the q-independent self-energy
    call gf%qindependent_selfenergy(qp, pdr, uc, fc, fct, di, tmr_calc, mw, mem, opts%verbosity+2)

    ! Operation actual operation, the self-energy
    call gf%generate(qpoint, polariton, uc, fc, fct, fcf, qp, dr, pdr, tmr_calc, mw, mem, opts%verbosity+2)

    ! Dump to file
    if ( mw%talk ) then
        call write_polariton_lineshape_to_hdf5(gf, uc, qpoint, phonon, polariton, dir, di, qp, opts%enhet, opts%temperature, 'outfile.polariton_lineshape.hdf5', mem, opts%verbosity, opts%dielectric)
    endif
end block singleq
endif

if ( opts%qpointpath ) then
qppath: block
    type(lo_polariton_bandstructure) :: pbs
    type(lo_spectralfunction_helper) :: isf

    ! Start the calculation timer
    call tmr_calc%start()

    if (mw%talk) then
        write (*, *) ''
        write (*, *) 'Caltulating polariton green functions on a path'
        opts%verbosity = opts%verbosity + 1
    end if

    ! Get harmonic phonons along the path. Not sure is this one is actually
    !call bs%generate(uc, fc, timereversal=opts%timereversal, mw=mw, mem=mem, verbosity=opts%verbosity, npts=opts%nq_on_path, readpathfromfile=opts%readpathfromfile, stride=opts%stride)

    call tmr_calc%tock('harmonic phonons on path')

    ! Create polariton bandstructure on path?
    call pbs%generate(uc, fc, timereversal=opts%timereversal, mw=mw, mem=mem, verbosity=opts%verbosity, npts=opts%nq_on_path, readpathfromfile=opts%readpathfromfile, stride=opts%stride)

    call tmr_calc%tock('harmonic polaritons on path')

    ! Calculate polariton greensfunction thing along path
    !call mem%assertzero(__FILE__,__LINE__,comm=mw%comm)
    call create_polariton_spectral_function_along_path(pbs, uc, fc, fct, fcf, di, qp, isf, dr, pdr, opts, tmr_calc, mw, mem)

    ! Dump this
    if (mw%talk) then
        write (*, *) '... writing output'
        call pbs%write_to_hdf5(uc, opts%enhet, 'outfile.polariton_dispersion_relations.hdf5', mem)

        call pbs%write_spectral_function_to_hdf5(opts%enhet, 'outfile.polariton_sqe.hdf5')
    end if

    ! Report timings
    call tmr_calc%stop()
    call tmr_calc%dump(mw, 'Timings:')
end block qppath
endif

!write(*,*) 'done here for now'
!stop

! ! Calculate spectral function on a (closed) grid
! if (opts%grid) then
!     makegrid: block
!         type(lo_spectralfunction_helper) :: sf
!         type(lo_thermal_conductivity) :: tc

!         ! Start the calculation timer
!         call tmr_calc%start()

!         if (mw%talk) then
!             write (*, *) ''
!             write (*, *) 'Calculating the spectral functions on a grid'
!         end if

!         if (opts%meshtype .ne. 2) then
!             call lo_stop_gracefully(['Grid calculations need FFT meshes'], lo_exitcode_param, __FILE__, __LINE__, mw%comm)
!         end if

!         ! Calculate the self-energy on a closed grid
!         call get_selfenergy_on_closed_grid(sf, tc, pd, qp, dr, uc, fc, fct, fcf, ise, opts, tmr_calc, mw, mem, opts%verbosity + 1)

!         call tmr_calc%tick()
!         ! Store the calculated spectral function to file
!         if (mw%r .eq. mw%n - 1) then
!             call sf%write_to_hdf5('outfile.grid_spectral_function.hdf5')
!             ! Destroy sf here!
!         end if

!         ! Dump thermal transport to file
!         call tc%write_to_hdf5(qp, dr, uc, 'outfile.thermal_conductivity.hdf5', opts%enhet, mw, mem)

!         ! Dump phonon dos to file
!         if (mw%talk) then
!             call pd%write_to_hdf5(uc, opts%enhet, 'outfile.phonon_spectralfunction_dos.hdf5', mem)
!         end if

!         call tmr_calc%tock('io')

!         ! Report timings
!         call tmr_calc%stop()
!         call tmr_calc%dump(mw, 'Timings:')
!     end block makegrid
! end if

if (opts%phonondos) then
    makedos: block
        type(lo_spectralfunction_helper) :: sf
        !type(lo_thermal_conductivity) :: tc

        call tmr_calc%start()

        if (mw%talk) write (*, *) ''
        if (mw%talk) write (*, *) 'Calculating the polariton density of states'

        call lo_calculate_anharmonic_polariton_dos(uc,fc,fct,fcf,di,qp,sf,dr,pdr,opts,tmr_calc,mw,mem)

        call lo_calculate_polariton_dos(uc,fc,fct,fcf,di,qp,sf,dr,pdr,opts,tmr_calc,mw,mem)

        ! ! Store the calculated spectral function to file
        ! if (mw%r .eq. mw%n - 1) then
        !     call sf%write_to_hdf5('outfile.grid_spectral_function.hdf5')
        !     ! Destroy sf here!
        ! end if

        ! Dump the dos to file
        if (mw%talk) then
            ! Dump thermal conductivity here
            ! call pd%write_to_file(uc, opts%enhet, 'outfile.phonon_spectralfunction_dos')
            ! call pd%write_to_hdf5(uc, opts%enhet, 'outfile.phonon_spectralfunction_dos.hdf5', mem)
        end if

        ! ! Dump all the data on the dos grid to file
        ! if (mw%talk .and. opts%dumpgrid) then
        !     call drd%write_to_hdf5(qpd, uc, 'outfile.grid_dispersions.hdf5', mem)
        ! end if

        ! call tmr_calc%stop()
        ! call tmr_calc%dump(mw, 'Timings:')
    end block makedos
end if

! All done, print timings
if (mw%talk) then
    write(lo_iou,*) ''
    write(lo_iou,*) 'All done!'
    ! timer_total = walltime() - timer_total
    ! write (*, *) ' '
    ! write (*, *) ' Timings:'
    ! write (*, *) '              initialization:', timer_init
    ! write (*, *) '                       total:', timer_total
end if
! Kill MPI
call mw%destroy()

end program
