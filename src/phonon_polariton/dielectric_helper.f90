submodule(lo_dielectric) lo_dielectric_helper
!! Helper routines for Raman/IR stuff
implicit none
contains

!> calculate the first order matrix elements
module subroutine return_firstorder_Zlambda(p,polariton,fc,Zlambda)
    !> structure
    type(lo_crystalstructure), intent(in) :: p
    !> polariton
    type(lo_polariton_qpoint), intent(in) :: polariton
    !> second order force constant
    type(lo_forceconstant_secondorder), intent(in) :: fc
    !> matrix element
    complex(r8), dimension(:,:), intent(out) :: Zlambda

    integer :: imode,iatom,ialpha,imu,inu,i

    Zlambda=0.0_r8
    do imode=4,size(polariton%omega)
        if ( polariton%omega(imode) .lt. lo_freqtol ) cycle
        ! First the ionic part
        do iatom=1,p%na
        do ialpha=1,3
            i=(iatom-1)*3+ialpha
            do imu=1,3
                Zlambda(imu,imode)=Zlambda(imu,imode) + polariton%theta( i,imode )*fc%loto%born_effective_charges(imu,ialpha,iatom)
            enddo
        enddo
        enddo
        ! Then the purely dielectric part? No, that's eps_infty.
        do inu=1,3
            i=p%na*3+inu
            do imu=1,3
                !Zlambda(imu,imode)=Zlambda(imu,imode) + polariton%theta(i,imode)*fc%loto%eps(imu,inu) !*4*lo_pi !*sqrt(2.0_r8)
            enddo
        enddo
    enddo
    Zlambda=lo_chop(Zlambda,1E-12_r8)
    Zlambda=Zlambda*sqrt(4*lo_pi)

    ! There might be some factors of 4pi, volume and so on. Later problem.
end subroutine

end submodule
