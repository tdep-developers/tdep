submodule(lo_polariton_selfenergy) lo_polariton_selfenergy_electric
implicit none
contains

!> calculate the purely dielectric part of the self-energy
module subroutine dielectric_selfenergy(gf,qp,dr,uc,fc,di,tmr,mw,mem,verbosity)
    !> polariton greensfunction
    class(lo_polariton_gf), intent(inout) :: gf
    !> qpoint mesh
    class(lo_qpoint_mesh), intent(in) :: qp
    !> polariton dispersions
    type(lo_polariton_dispersions), intent(in) :: dr
    !> crystal structure
    type(lo_crystalstructure), intent(in) :: uc
    !> second order forceconstant
    type(lo_forceconstant_secondorder), intent(inout) :: fc
    !> dielectric interactions
    type(lo_dielectric_tensor), intent(in) :: di
    !> timer
    type(lo_timer), intent(inout) :: tmr
    !> MPI communicator
    type(lo_mpi_helper), intent(inout) :: mw
    !> Memory tracker
    type(lo_mem_helper), intent(inout) :: mem
    !> how much to talk
    integer, intent(in) :: verbosity

    type(lo_polariton_qpoint) :: polariton
    type(lo_qpoint) :: qpoint
    complex(r8), dimension(:,:,:), allocatable :: Zlambda,Elambda,matrixelements
    complex(r8), dimension(:,:,:,:), allocatable :: chi_lambda
    complex(r8), dimension(:,:,:,:), allocatable :: eps_chi_eps_lambda,Zlambdalambda
    complex(r8), dimension(:,:), allocatable :: theta3
    real(r8), dimension(3) :: qvec3
    real(r8) :: t0
    integer, dimension(:,:), allocatable :: permutations
    integer :: iq

    setopts: block
        type(lo_phonon_dispersions_qpoint) :: phonon
        type(lo_photon_qpoint) :: photon

        ! We hard-code this to be calculated at Gamma, which makes the
        ! most sense I believe.
        qpoint%r = 0.0_r8
        call lo_get_small_group_of_qpoint(qpoint, uc)
        call phonon%generate(fc, uc, mem, qpoint)
        call photon%generate(uc, fc, qpoint)
        call polariton%generate(phonon, photon, uc, fc, mem, qpoint)

        ! Some space for intermediate matrix elements?
        call mem%allocate(Zlambda,[3,dr%n_mode,3],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(Elambda,[3,dr%n_mode,3],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(chi_lambda,[3,3,dr%n_mode,3],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(eps_chi_eps_lambda,[3,3,dr%n_mode,3],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(Zlambdalambda,[3,dr%n_mode,dr%n_mode,3],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        call mem%allocate(matrixelements,[dr%n_mode,dr%n_mode,dr%n_mode],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        Zlambda=0.0_r8
        Elambda=0.0_r8
        chi_lambda=0.0_r8
        eps_chi_eps_lambda=0.0_r8
        Zlambdalambda=0.0_r8
        matrixelements=0.0_r8

        ! We need some space for the third frequency, eigenvector and
        ! q-vector. Perhaps just the eigenvector is good enough for now.
        call mem%allocate(theta3,[uc%na*3+3,dr%n_mode],persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
        theta3=0.0_r8

        ! We need some permutations
        call lo_permutations(permutations,3)

        ! Intermediate space for the self-energy:
        gf%im_dielectric=0.0_r8
    end block setopts
    call tmr%tock('prep q-independent self-energy')

    ! A majority of polariton matrix elements disappear away
    ! from the zone center. So the q=q'=q''=0 term needs to
    ! be treated separately.
    zonecenter: block
        complex(r8), dimension(3,3) :: cm0
        complex(r8), dimension(3) :: cv0,cv1
        real(r8), dimension(3,3) :: ieps
        integer :: imode,jmode,kmode,iatom,jatom,ipair,ialpha,ibeta

        ! First the Born charge matrix elements
        Zlambda=0.0_r8
        if ( di%n_Z_singlet .gt. 0 ) then
            do imode=1,dr%n_mode
                do iatom=1,uc%na
                    ! For \lambda
                    cv0=polariton%theta( (iatom-1)*3+1:iatom*3,imode )
                    Zlambda(:,imode,1)=Zlambda(:,imode,1)+matmul( di%Z_singlet(:,:,iatom),cv0 )
                enddo
            enddo
        elseif ( fc%polar ) then
            do imode=1,dr%n_mode
                do iatom=1,uc%na
                    ! For \lambda
                    cv0=polariton%theta( (iatom-1)*3+1:iatom*3,imode )
                    Zlambda(:,imode,1)=Zlambda(:,imode,1)+matmul( fc%loto%born_effective_charges(:,:,iatom),cv0 )
                enddo
            enddo
        endif

        ! Then we have Raman matrix element as well as the version
        ! sandwiched between two inverse dielectric tensors.
        eps_chi_eps_lambda=0.0_r8
        chi_lambda=0.0_r8
        ieps=0.0_r8
        if ( di%n_eps_singlet .gt. 0 ) then
            ieps=lo_invert3x3matrix(di%eps_inf)

            do imode=1,dr%n_mode
                ! For \lambda
                cm0=0.0_r8
                do iatom=1,uc%na
                    cv0=polariton%theta( (iatom-1)*3+1:iatom*3,imode )
                    do ialpha=1,3
                        cm0=cm0+di%eps_singlet(iatom)%m(:,:,ialpha)*cv0(ialpha)
                    enddo
                enddo
                chi_lambda(:,:,imode,1)=cm0
                eps_chi_eps_lambda(:,:,imode,1)=matmul(matmul(ieps,cm0),ieps)
            enddo
        endif

        ! Electric field per mode
        Elambda=0.0_r8
        do imode=1,dr%n_mode
            cv0=polariton%theta( uc%na*3+1:(uc%na+1)*3,imode )
            Elambda(:,imode,1)=-cv0*lo_imag
        enddo

        ! And finally the Z-lambda-lambda term. Three distinct combinations:
        Zlambdalambda=0.0_r8
        if ( di%n_Z_pair .gt. 0 ) then
            ! Then lambda'-lambda'' variant. Exist for all q'
            do imode=1,dr%n_mode
            do jmode=1,dr%n_mode
                do ipair=1,di%n_Z_pair
                    iatom=di%Z_pair(ipair)%a1
                    jatom=di%Z_pair(ipair)%a2
                    cv0=polariton%theta((iatom-1)*3+1:iatom*3,imode )
                    cv1=polariton%theta((iatom-1)*3+1:iatom*3,jmode )
                    do ialpha=1,3
                    do ibeta=1,3
                        Zlambdalambda(:,imode,jmode,1)=Zlambdalambda(:,imode,jmode,1) + di%Z_pair(ipair)%m(:,ialpha,ibeta)*cv0(ialpha)*cv1(ibeta)
                    enddo
                    enddo
                enddo
            enddo
            enddo
        endif

        ! So, now I can perhaps combine all this to sensible matrix elements?
        matrixelements=0.0_r8
        do imode=1,dr%n_mode
        do jmode=1,dr%n_mode
        do kmode=1,dr%n_mode
            matrixelements(imode,jmode,kmode)=matrixelements(imode,jmode,kmode)+&
                dot_product(Zlambda(:,imode,1),matmul( eps_chi_eps_lambda(:,:,imode,1),Zlambda(:,kmode,1) ))/uc%volume*4*lo_pi
            matrixelements(imode,jmode,kmode)=matrixelements(imode,jmode,kmode)+&
                dot_product(Zlambda(:,imode,1),matmul(ieps,Zlambdalambda(:,jmode,kmode,1)))/uc%volume*4*lo_pi
        enddo
        enddo
        enddo

    end block zonecenter

    ! We'll do the q-point loop as an outer loop, and parallelize over this.
    ! I could parallelize tighter but I doubt it's worth it right now.
    ! I will calculate all-all matrix elements since I don't understand how
    ! to transform things in polariton space just yet.
    t0=walltime()
    if ( verbosity .gt. 0 ) call lo_progressbar_init()

    qploop: do iq=1,qp%n_full_point
        ! Make it parallel
        if ( mod(iq,mw%n) .ne. mw%r ) cycle

        ! Get things at the third q-point? The third q-point
        ! is negative the second q-point, simple enough.
        qvec3=-qp%ap(iq)%r
        ! And the third eigenvector is just conjugate the second.
        theta3=conjg(dr%aq(iq)%theta)

        ! First we calculate the consituent pieces of the matrix elements.
        partialelements: block
            complex(r8), dimension(3,3) :: cm0
            complex(r8), dimension(3) :: cv0,cv1
            complex(r8) :: expiqr
            real(r8), dimension(3,3) :: ieps
            real(r8) :: qdotr
            integer :: imode,jmode,iatom,jatom,ipair,ialpha,ibeta

            ! First the Born charge matrix elements
            Zlambda=0.0_r8
            if ( di%n_Z_singlet .gt. 0 ) then
                do imode=1,dr%n_mode
                    do iatom=1,uc%na
                        ! For \lambda
                        cv0=polariton%theta( (iatom-1)*3+1:iatom*3,imode )
                        Zlambda(:,imode,1)=Zlambda(:,imode,1)+matmul( di%Z_singlet(:,:,iatom),cv0 )
                        ! For \lambda'
                        cv0=dr%aq(iq)%theta( (iatom-1)*3+1:iatom*3,imode )
                        Zlambda(:,imode,2)=Zlambda(:,imode,2)+matmul( di%Z_singlet(:,:,iatom),cv0 )
                        ! For \lambda''
                        cv0=theta3( (iatom-1)*3+1:iatom*3,imode )
                        Zlambda(:,imode,3)=Zlambda(:,imode,3)+matmul( di%Z_singlet(:,:,iatom),cv0 )
                    enddo
                enddo
            elseif ( fc%polar ) then
                do imode=1,dr%n_mode
                    do iatom=1,uc%na
                        ! For \lambda
                        cv0=polariton%theta( (iatom-1)*3+1:iatom*3,imode )
                        Zlambda(:,imode,1)=Zlambda(:,imode,1)+matmul( fc%loto%born_effective_charges(:,:,iatom),cv0 )
                        ! For \lambda'
                        cv0=dr%aq(iq)%theta( (iatom-1)*3+1:iatom*3,imode )
                        Zlambda(:,imode,2)=Zlambda(:,imode,2)+matmul( fc%loto%born_effective_charges(:,:,iatom),cv0 )
                        ! For \lambda''
                        cv0=theta3( (iatom-1)*3+1:iatom*3,imode )
                        Zlambda(:,imode,3)=Zlambda(:,imode,3)+matmul( fc%loto%born_effective_charges(:,:,iatom),cv0 )
                    enddo
                enddo
            endif

            ! Then we have Raman matrix element as well as the version
            ! sandwiched between two inverse dielectric tensors.
            eps_chi_eps_lambda=0.0_r8
            if ( di%n_eps_singlet .gt. 0 ) then
                ieps=lo_invert3x3matrix(di%eps_inf)

                do imode=1,dr%n_mode
                    ! For \lambda
                    cm0=0.0_r8
                    do iatom=1,uc%na
                        cv0=polariton%theta( (iatom-1)*3+1:iatom*3,imode )
                        do ialpha=1,3
                            cm0=cm0+di%eps_singlet(iatom)%m(:,:,ialpha)*cv0(ialpha)
                        enddo
                    enddo
                    chi_lambda(:,:,imode,1)=cm0
                    eps_chi_eps_lambda(:,:,imode,1)=matmul(matmul(ieps,cm0),ieps)

                    ! For \lambda'
                    cm0=0.0_r8
                    do iatom=1,uc%na
                        cv0=dr%aq(iq)%theta( (iatom-1)*3+1:iatom*3,imode )
                        do ialpha=1,3
                            cm0=cm0+di%eps_singlet(iatom)%m(:,:,ialpha)*cv0(ialpha)
                        enddo
                    enddo
                    chi_lambda(:,:,imode,2)=cm0
                    eps_chi_eps_lambda(:,:,imode,2)=matmul(matmul(ieps,cm0),ieps)

                    ! For \lambda''
                    cm0=0.0_r8
                    do iatom=1,uc%na
                        cv0=theta3( (iatom-1)*3+1:iatom*3,imode )
                        do ialpha=1,3
                            cm0=cm0+di%eps_singlet(iatom)%m(:,:,ialpha)*cv0(ialpha)
                        enddo
                    enddo
                    chi_lambda(:,:,imode,3)=cm0
                    eps_chi_eps_lambda(:,:,imode,3)=matmul(matmul(ieps,cm0),ieps)
                enddo
            endif

            ! Electric field per mode
            Elambda=0.0_r8
            do imode=1,dr%n_mode
                cv0=polariton%theta( uc%na*3+1:(uc%na+1)*3,imode )
                Elambda(:,imode,1)=-cv0*lo_imag
                cv0=dr%aq(iq)%theta( uc%na*3+1:(uc%na+1)*3,imode )
                Elambda(:,imode,2)=-cv0*lo_imag
                cv0=theta3( uc%na*3+1:(uc%na+1)*3,imode )
                Elambda(:,imode,3)=-cv0*lo_imag
            enddo

            ! And finally the Z-lambda-lambda term. Three distinct combinations:
            Zlambdalambda=0.0_r8
            if ( di%n_Z_pair .gt. 0 ) then
                ! First variant, the lambda-lambda' version?
                if ( norm2(qp%ap(iq)%r) .lt. lo_tiny ) then
                    do imode=1,dr%n_mode
                    do jmode=1,dr%n_mode
                        do ipair=1,di%n_Z_pair
                            iatom=di%Z_pair(ipair)%a1
                            jatom=di%Z_pair(ipair)%a2
                            cv0=polariton%theta( (iatom-1)*3+1:iatom*3,imode )
                            cv1=dr%aq(iq)%theta( (jatom-1)*3+1:jatom*3,jmode )
                            qdotr=0.0_r8 ! since q=\Gamma dot_product(di%Z_pair(ipair)%lv,qpoint%r)*lo_twopi
                            expiqr=cmplx(cos(qdotr),sin(qdotr),r8)
                            do ialpha=1,3
                            do ibeta=1,3
                                Zlambdalambda(:,imode,jmode,3)=Zlambdalambda(:,imode,jmode,3) + di%Z_pair(ipair)%m(:,ialpha,ibeta)*cv0(ialpha)*cv1(ibeta)*expiqr
                            enddo
                            enddo
                        enddo
                    enddo
                    enddo
                endif

                ! Then lambda'-lambda'' variant. Exist for all q'
                do imode=1,dr%n_mode
                do jmode=1,dr%n_mode
                    do ipair=1,di%n_Z_pair
                        iatom=di%Z_pair(ipair)%a1
                        jatom=di%Z_pair(ipair)%a2
                        cv0=dr%aq(iq)%theta( (iatom-1)*3+1:iatom*3,imode )
                        cv1=theta3( (jatom-1)*3+1:jatom*3,jmode )
                        qdotr=dot_product(di%Z_pair(ipair)%lv,qp%ap(iq)%r)*lo_twopi
                        expiqr=cmplx(cos(qdotr),sin(qdotr),r8)
                        do ialpha=1,3
                        do ibeta=1,3
                            Zlambdalambda(:,imode,jmode,1)=Zlambdalambda(:,imode,jmode,1) + di%Z_pair(ipair)%m(:,ialpha,ibeta)*cv0(ialpha)*cv1(ibeta)*expiqr
                        enddo
                        enddo
                    enddo
                enddo
                enddo

                ! And finally the lambda-lambda'' variant
                if ( norm2(qp%ap(iq)%r) .lt. lo_tiny ) then
                    do imode=1,dr%n_mode
                    do jmode=1,dr%n_mode
                        do ipair=1,di%n_Z_pair
                            iatom=di%Z_pair(ipair)%a1
                            jatom=di%Z_pair(ipair)%a2
                            cv0=polariton%theta( (iatom-1)*3+1:iatom*3,imode )
                            cv1=theta3( (jatom-1)*3+1:jatom*3,jmode )
                            qdotr=0.0_r8 ! since q=\Gamma
                            expiqr=cmplx(cos(qdotr),sin(qdotr),r8)
                            do ialpha=1,3
                            do ibeta=1,3
                                Zlambdalambda(:,imode,jmode,2)=Zlambdalambda(:,imode,jmode,2) + di%Z_pair(ipair)%m(:,ialpha,ibeta)*cv0(ialpha)*cv1(ibeta)*expiqr
                            enddo
                            enddo
                        enddo
                    enddo
                    enddo
                endif
            endif
        end block partialelements

        ! And here I can finally construct all the permutation we need.
        fixpermutations: block
            real(r8), parameter :: eps0=1.0_r8/4.0_r8/lo_pi
            real(r8), parameter :: permutation_prefactor=1.0_r8/6.0_r8
            real(r8), dimension(3,3) :: ieps
            complex(r8), dimension(3,3) :: Zlp,Elp,ZZlp
            complex(r8), dimension(3,3,3) :: chilp,chiepslp
            complex(r8) :: c0,c1,c2,c3

            integer :: iperm,imode,jmode,kmode,i,j,k

            if ( di%n_Z_pair .gt. 0 ) then
                ieps=lo_invert3x3matrix(di%eps_inf)
            else
                ieps=0.0_r8
            endif

            ! This is the worst case scenario, here we need
            ! to consider all permutations explicitly!
            if ( norm2(qp%ap(iq)%r) .lt. lo_tiny ) then
                do imode=1,dr%n_mode
                do jmode=1,dr%n_mode
                do kmode=1,dr%n_mode
                    ! This should get the first matrix element!
                    Zlp(:,1)=Zlambda(:,imode,1)
                    Zlp(:,2)=Zlambda(:,jmode,2)
                    Zlp(:,3)=Zlambda(:,kmode,3)

                    elp(:,1)=Elambda(:,imode,1)
                    elp(:,2)=Elambda(:,jmode,2)
                    elp(:,3)=Elambda(:,kmode,3)



                    chilp(:,:,1)=chi_lambda(:,:,imode,1)
                    chilp(:,:,2)=chi_lambda(:,:,jmode,2)
                    chilp(:,:,3)=chi_lambda(:,:,kmode,3)

                    chiepslp(:,:,1)=eps_chi_eps_lambda(:,:,imode,1)
                    chiepslp(:,:,2)=eps_chi_eps_lambda(:,:,jmode,2)
                    chiepslp(:,:,3)=eps_chi_eps_lambda(:,:,kmode,3)

                    ZZlp(:,1)=Zlambdalambda(:,jmode,kmode,1)
                    ZZlp(:,2)=Zlambdalambda(:,imode,kmode,2)
                    ZZlp(:,3)=Zlambdalambda(:,imode,jmode,3)

                    c0=0.0_r8
                    c1=0.0_r8
                    c2=0.0_r8
                    c3=0.0_r8
                    do iperm=1,6
                        i=permutations(1,iperm)
                        j=permutations(2,iperm)
                        k=permutations(3,iperm)
                        c0=c0+dot_product(Zlp(:,i),matmul(chiepslp(:,:,j),Zlp(:,k)))

                        c1=c1+dot_product(Elp(:,j),matmul(chilp(:,:,i),Elp(:,k)))

                        c2=c2+dot_product(Zlp(:,i),matmul(ieps,ZZlp(:,i)))

                        c3=c3+dot_product(elp(:,i),ZZlp(:,i))
                    enddo
                    c0=c0/uc%volume/eps0
                    c0=c0*permutation_prefactor



                    c1=c1*eps0*0.5_r8
                    c1=c1*permutation_prefactor

                    c2=c2/uc%volume/eps0
                    c2=c2*permutation_prefactor

                    c3=c3*permutation_prefactor

                    matrixelements(imode,jmode,kmode)=c0+c1+c2+c3
                enddo
                enddo
                enddo
            else
                ! Nonzero q' and q'', the first two matrix elements are zero.
                c0=0.0_r8
                c1=0.0_r8
                do imode=1,dr%n_mode
                do jmode=1,dr%n_mode
                do kmode=1,dr%n_mode
                    ! This should get the first matrix element!
                    Zlp(:,1)=Zlambda(:,imode,1)
                    Zlp(:,2)=Zlambda(:,jmode,2)
                    Zlp(:,3)=Zlambda(:,kmode,3)

                    elp(:,1)=Elambda(:,imode,1)
                    elp(:,2)=Elambda(:,jmode,2)
                    elp(:,3)=Elambda(:,kmode,3)

                    ZZlp(:,1)=Zlambdalambda(:,jmode,kmode,1)
                    ZZlp(:,2)=Zlambdalambda(:,imode,kmode,2)
                    ZZlp(:,3)=Zlambdalambda(:,imode,jmode,3)

                    c2=0.0_r8
                    c3=0.0_r8
                    do iperm=1,6
                        i=permutations(1,iperm)
                        if ( i .ne. 1 ) cycle
                        !j=permutations(2,iperm)
                        !k=permutations(3,iperm)

                        c2=c2+dot_product(Zlp(:,i),matmul(ieps,ZZlp(:,i)))

                        c3=c3+dot_product(elp(:,i),ZZlp(:,i))
                    enddo

                    c2=c2/uc%volume/eps0
                    c2=c2*permutation_prefactor

                    c3=c3*permutation_prefactor

                    matrixelements(imode,jmode,kmode)=c0+c1+c2+c3

                    c2=0.0_r8
                    c2=dot_product(Elambda(:,kmode,3),matmul(chi_lambda(:,:,imode,1),Elambda(:,jmode,2)))
                    matrixelements(imode,jmode,kmode)=matrixelements(imode,jmode,kmode)+c2*1000
                    matrixelements(imode,kmode,jmode)=matrixelements(imode,kmode,jmode)+c2*1000
                enddo
                enddo
                enddo
            endif

        end block fixpermutations
        call tmr%tock('polariton matrix elements')

        actualselfenergy: block
            real(r8), dimension(:), allocatable :: buf
            real(r8) :: pref,s2,s3,sigma,om2,om3,psisquare,invf,plf1,plf2
            integer :: b1,b2,b3,ilo,ihi,ii,jj,i

            call mem%allocate(buf,gf%n_energy,scalable=.false.,persistent=.false.,file=__FILE__,line=__LINE__)
            buf=0.0_r8

            invf = real(gf%n_energy,r8)/gf%energy_axis(gf%n_energy)

            do b1 = 1, gf%n_mode
                ! Prefactor for this q-point
                pref = qp%ap(iq)%integration_weight
                pref = pref*lo_pi/2.0_r8
                ! Slightly smarter version that should be a little faster.
                do b2 = 1, gf%n_mode
                do b3 = 1, gf%n_mode
                    ! reset buffer
                    buf = 0.0_r8
                    ilo = lo_hugeint
                    ihi = -lo_hugeint
                    ! Get the smearing parameter, in case it's adaptive
                    select case (gf%integrationtype)
                    case (1)
                        !s2=sr%default_smearing(b2)*smearing_prefactor
                        !s3=sr%default_smearing(b3)*smearing_prefactor
                        !sigma=sqrt(s2**2 + s3**2)
                        sigma=gf%smearing_prefactor/lo_frequency_Hartree_to_THz
                    case (2)
                        s2 = qp%adaptive_sigma(qp%ap(iq)%radius,  dr%aq(iq)%vel(:,b2), dr%default_smearing(b2), gf%smearing_prefactor)
                        s3 = qp%adaptive_sigma(qp%ap(iq)%radius, -dr%aq(iq)%vel(:,b3), dr%default_smearing(b3), gf%smearing_prefactor)
                        sigma = sqrt(s2**2 + s3**2)
                    end select
                    ! fetch frequencies
                    !om1 = polariton%omega(b1) !sr%omega1(b1)
                    om2 = dr%aq(iq)%omega(b2)
                    om3 = dr%aq(iq)%omega(b3)
                    ! Planck pre-factors
                    plf1 = 1.0_r8 + lo_planck(gf%temperature, om2) + lo_planck(gf%temperature, om3)
                    plf2 = lo_planck(gf%temperature, om3) - lo_planck(gf%temperature, om2)
                    ! Get the S-function thingy:

                    ! delta(bigOM-om2-om3)
                    ii = max(floor((om2 + om3 - 4*sigma)*invf), 1)
                    jj = min(ceiling((om2 + om3 + 4*sigma)*invf), gf%n_energy)
                    ilo = min(ilo, ii)
                    ihi = max(ihi, jj)
                    do i = ii, jj
                        buf(i) = buf(i) + plf1*lo_gauss(gf%energy_axis(i), om2 + om3, sigma)
                    end do

                    ! delta(bigOM+om2+om3)
                    ii = max(floor((-om2 - om3 - 4*sigma)*invf), 1)
                    jj = min(ceiling((-om2 - om3 + 4*sigma)*invf), gf%n_energy)
                    ilo = min(ilo, ii)
                    ihi = max(ihi, jj)
                    do i = ii, jj
                        buf(i) = buf(i) - plf1*lo_gauss(gf%energy_axis(i), -om2 - om3, sigma)
                    end do

                    ! delta(bigOM-om2+om3)
                    ii = max(floor((om2 - om3 - 4*sigma)*invf), 1)
                    jj = min(ceiling((om2 - om3 + 4*sigma)*invf), gf%n_energy)
                    ilo = min(ilo, ii)
                    ihi = max(ihi, jj)
                    do i = ii, jj
                        buf(i) = buf(i) + plf2*lo_gauss(gf%energy_axis(i), om2 - om3, sigma)
                    end do

                    ! delta(bigOM+om2-om3)
                    ii = max(floor((-om2 + om3 - 4*sigma)*invf), 1)
                    jj = min(ceiling((-om2 + om3 + 4*sigma)*invf), gf%n_energy)
                    ilo = min(ilo, ii)
                    ihi = max(ihi, jj)
                    do i = ii, jj
                        buf(i) = buf(i) - plf2*lo_gauss(gf%energy_axis(i), -om2 + om3, sigma)
                    end do

                    ! Increment the self-energy
                    if (ilo .lt. ihi) then
                        psisquare = abs( matrixelements(b1, b2, b3)*conjg(matrixelements(b1, b2, b3)) )*pref
                        gf%im_dielectric(ilo:ihi, b1) = gf%im_dielectric(ilo:ihi, b1) + buf(ilo:ihi)*psisquare
                    end if
                end do
                end do

            end do

            call mem%deallocate(buf,scalable=.false.,persistent=.false.,file=__FILE__,line=__LINE__)
        end block actualselfenergy
        call tmr%tock('polariton kinematics')

        if (verbosity .gt. 0) then
        !    if (lo_trueNtimes(iq, 127, qp%n_full_point)) call lo_progressbar(' ... threephonon imaginary selfenergy', iq, qp%n_full_point,walltime()-t0)
        end if

    enddo qploop

    ! Sync across ranks?
    call mw%allreduce('sum',gf%im_dielectric)

    call mem%deallocate(Zlambda,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    call mem%deallocate(Elambda,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    call mem%deallocate(chi_lambda,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    call mem%deallocate(eps_chi_eps_lambda,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    call mem%deallocate(Zlambdalambda,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    call mem%deallocate(theta3,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)
    call mem%deallocate(matrixelements,persistent=.false.,scalable=.false.,file=__FILE__,line=__LINE__)

    if (verbosity .gt. 0) then
        call lo_progressbar(' ... dielectric imaginary selfenergy', qp%n_full_point, qp%n_full_point, walltime()-t0)
    end if

end subroutine

end submodule
