! =====================================================================
! NAME       : ic_velocity.f90
! DESCRIPTION: Initial conditions for all VelocityBase solver classes.
!              These initial conditions can be used to initialize
!              velocities in other solver classes, using composition of
!              initial condition operators, as long as no correlation
!              between the fields is needed.
!
! Initial conditions avaliable:
!   read_v       : Reads velocity from an input file numbered by stat
!   null_v       : Null velocity field
!   cbnoise_v    : Incompressible noise that satisfies no-slip at the
!                  walls (Clever & Busse)
!
! SPECTER version of GHOST's ic_velocity.f90 (new_paradigm branch).
! cbnoise_v is the noise of examples/initialv.f90 of SPECTER
! (M. Fontana).
!
! DATE       : 01/16/26 (PDM)
! =====================================================================

module ic_velocity
  USE icbase_mod

  IMPLICIT NONE

  ! ================= Initial conditions supported ====================
  type, extends(icBase) :: icRead_v
    contains
      procedure :: init_GState => init_readv
  end type icRead_v
  type, extends(icBase) :: icNull_v
    contains
      procedure :: init_GState => init_nullv
  end type icNull_v
  type, extends(icBase) :: icCbnoise_v
    contains
      procedure :: init_GState => init_cbnoisev
  end type icCbnoise_v
! type, extends(icBase) :: icUserdef_v
!   contains
!     procedure :: init_GState => init_userdefv
! end type icUserdef_v

CONTAINS

  ! ===================================================================
  ! Initial conditions
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Read the velocity field from restart files
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine init_readv(this,solver,state)
    use gstate_mod
    use hd_mod
    use iovar
    use status
    use filefmt
    implicit none

    class    (icRead_v), intent   (in)          :: this
    class(EquationBase), intent(inout)          :: solver
    type   (GStateComp), intent(inout)          :: state(:)
    real   (kind=GP), pointer, dimension(:,:,:) :: R1,R2,R3
    complex(kind=GP), pointer, dimension(:,:)   :: C1
    logical                                     :: bret

    if ((stat .eq. 0).and.(solver%myrank_ .eq. 0)) then
      stop 'Cannot read files if starting a new run with stat=0'
    endif
    call solver%workspace_%get_real_tmp(R1,bret)
    call solver%workspace_%get_real_tmp(R2,bret)
    call solver%workspace_%get_real_tmp(R3,bret)
    call solver%workspace_%get_complex_tmp(C1,bret)
    select type (solver)
    class is (VelocityBase)
      tind = int(stat)
      WRITE(ext, fmtext) tind
      call io_read(1,solver%idir_,'vr',ext,solver%planio_,R1)
      call io_read(1,solver%idir_,'vt',ext,solver%planio_,R2)
      call io_read(1,solver%idir_,'vp',ext,solver%planio_,R3)
      call vec_to_torpol(R1,R2,R3,C1,state(solver%VELOCITY)%ccomp)
      call dlr(C1,state(solver%VELOCITY+1)%ccomp)
    class default
      error stop "This solver does not support velocity field ICs"
    end select
    call solver%workspace_%free_real_tmp(R1)
    call solver%workspace_%free_real_tmp(R2)
    call solver%workspace_%free_real_tmp(R3)
    call solver%workspace_%free_complex_tmp(C1)
  end subroutine init_readv

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Null velocity
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine init_nullv(this,solver,state)
    use gstate_mod
    use hd_mod
    use grid
    use mpivars
    implicit none

    class    (icNull_v), intent   (in) :: this
    class(EquationBase), intent(inout) :: solver
    type   (GStateComp), intent(inout) :: state(:)
    integer                            :: lm,k

    select type (solver)
    class is (VelocityBase)
!$omp parallel do private (lm)
      DO k = 1,nrc
         DO lm = lmsta,lmend
            state(solver%VELOCITY  )%ccomp(lm,k) = 0.0_GP
            state(solver%VELOCITY+1)%ccomp(lm,k) = 0.0_GP
         END DO
      END DO
    class default
      error stop "This solver does not support velocity field ICs"
    end select
  end subroutine init_nullv


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Ruido incompresible que cumple el no deslizamiento en las
  !! dos paredes: el de Clever & Busse llevado a la cáscara. W
  !! con las funciones de Chandrasekhar-Reid en
  !! x = (r-rint)/d - 1/2, d = rext-rint (W = dW/dr = 0 en las
  !! paredes), y Z con sin(n pi (r-rint)/d) (Z = 0). Amplitudes al
  !! azar que decaen como W ~ k^-3 y Z ~ k^-2, con
  !! k^2 = l(l+1)/rm^2 + (lambda_n/d)^2 y rm el radio medio. Con
  !! m = 0 el coeficiente es real, y l = 0 queda afuera. Los números
  !! al azar se sacan para todos los lm en todas las tareas, así el
  !! ruido no depende de la cantidad de tareas. Se normaliza a
  !! <|u|^2> = u0 (normvec) y se guarda phi = D_l W; W la arma
  !! end_stage.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !   u0    : <|u|^2> of the velocity
  !   ldn   : minimum degree l
  !   lup   : maximum degree l
  !   nmin  : minimum Chandrasekhar-Reid harmonic
  !   nmax  : maximum Chandrasekhar-Reid harmonic
  subroutine init_cbnoisev(this,solver,state)
    use gstate_mod
    use hd_mod
    use grid
    use kes
    use var
    use status
    use random
    use mpivars
    use commtypes
    implicit none

    class (icCbnoise_v), intent   (in)        :: this
    class(EquationBase), intent(inout)        :: solver
    type   (GStateComp), intent(inout)        :: state(:)
    complex(kind=GP), pointer, dimension(:,:) :: C1
    complex(kind=GP)                          :: aw,az
    real   (kind=GP)                          :: u0
    real   (kind=GP)                          :: rm1,rmp,rmq,ll,d,rm,x
    real   (kind=GP)                          :: rcr(8)
    integer                                   :: ldn,lup,nmin,nmax
    integer                                   :: k,kk,lm
    logical                                   :: bret

    namelist/ cbnoise_v / u0,ldn,lup,nmin,nmax

    call solver%workspace_%get_complex_tmp(C1,bret)

    select type (solver)
    class is (VelocityBase)

    ! Read parameters from a namelist in the input file
    if ( myrank .eq. 0 ) then
      open(1,file=solver%infile_,status='unknown',form="formatted")
      read(1,NML=cbnoise_v)
      close(1)
    endif
    call mpi_bcast(u0    ,1,GC_REAL    ,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(ldn   ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(lup   ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(nmin  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)
    call mpi_bcast(nmax  ,1,MPI_INTEGER,0,MPI_COMM_WORLD,ierr)

    ! CR "wavenumbers"
    rcr = (/  4.73004074_GP,  7.85320462_GP, 10.99560784_GP, &
             14.13716549_GP, 17.27875966_GP, 20.42035225_GP, &
             23.56194490_GP, 26.70353756_GP /)
    d  = r(nr)-r(1)
    rm = (r(nr)+r(1))/2

    ! W in C1, Z in the state
    C1 = 0.0_GP
    state(solver%VELOCITY)%ccomp = 0.0_GP
    DO kk = nmin,nmax
    IF ( kk .le. 8 ) THEN
       rm1 = rcr(kk)
    ELSE
       rm1 = (kk+0.5_GP)*pi
    ENDIF
    DO lm = 1,nlm
       IF ((ell(lm).lt.ldn).OR.(ell(lm).gt.lup).OR.(ell(lm).eq.0)) CYCLE
       ll = REAL(ell(lm)*(ell(lm)+1),KIND=GP)
       ! W: phase and amplitude
       rmp = 2*pi*randu(seed)
       rmq = randu(seed)/sqrt(ll/rm**2+(rm1/d)**2)**3
       aw = rmq*(COS(rmp)+im*SIN(rmp))
       ! Z: phase and amplitude
       rmp = 2*pi*randu(seed)
       rmq = randu(seed)/(ll/rm**2+(kk*pi/d)**2)
       az = rmq*(COS(rmp)+im*SIN(rmp))
       IF ( emm(lm) .eq. 0 ) THEN
          aw = REAL(aw,KIND=GP)
          az = REAL(az,KIND=GP)
       ENDIF
       IF ((lm.lt.lmsta).OR.(lm.gt.lmend)) CYCLE
       DO k = 1,nr
          x = (r(k)-r(1))/d-0.5_GP
          IF ( MODULO(kk,2) .eq. 1 ) THEN
             C1(lm,k) = C1(lm,k)+aw*(COSH(rm1*x)/COSH(0.5_GP*rm1)- &
                        COS(rm1*x)/COS(0.5_GP*rm1))
          ELSE
             C1(lm,k) = C1(lm,k)+aw*(SINH(rm1*x)/SINH(0.5_GP*rm1)- &
                        SIN(rm1*x)/SIN(0.5_GP*rm1))
          ENDIF
          state(solver%VELOCITY)%ccomp(lm,k) =                     &
                state(solver%VELOCITY)%ccomp(lm,k)+                &
                az*SIN(kk*pi*(r(k)-r(1))/d)
       END DO
    END DO
    END DO

    ! Normalize, and phi = D_l W
    CALL normvec(C1,state(solver%VELOCITY)%ccomp,u0)
    CALL dlr(C1,state(solver%VELOCITY+1)%ccomp)

    class default
      error stop "This solver does not support velocity field ICs"
    end select

    call solver%workspace_%free_complex_tmp(C1)
  end subroutine init_cbnoisev

end module ic_velocity
