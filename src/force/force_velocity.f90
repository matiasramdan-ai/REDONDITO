! =====================================================================
! NAME       : force_velocity.f90
! DESCRIPTION: Forcing methods for all VelocityBase solver classes.
!              Each force needs an initial set up, and an update.
!              These forcing methods can be used to initialize and
!              update forcings on other solver classes, using
!              composition of operators, as long as no correlation
!              between the forces is needed.
!
! Forces avaliable:
!   null_fv    : Null forcing of the velocity field
!   cbnoise_fv : Incompressible noise that satisfies no-slip
!
! Update methods available:
!   constant_fv: Constant forcing (no method)
!   shuffle_fv : Slowly evolving random phases
!
! SPECTER version of GHOST's force_velocity.f90 (new_paradigm branch).
! cbnoise_fv with shuffle_fv is the time dependent forcing of SPECTER
! by G. Marchetti. REDONDITO: the forcing state is (F_Z, D_l F_W), the
! forcing of the equations of Z and phi for a solenoidal force
! f = curl curl (F_W e_r) + curl (F_Z e_r), in (lm,r).
!
! DATE       : 01/18/26 (PDM)
! =====================================================================

module force_velocity
  USE forcebase_mod

  IMPLICIT NONE

  ! ================= Forcing functions supported =====================
  type, extends(forceBase) :: forceNull_fv
    contains
      procedure :: init_GForce => init_nullfv
  end type forceNull_fv
  type, extends(forceBase) :: forceCbnoise_fv
    contains
      procedure :: init_GForce => init_cbnoisefv
  end type forceCbnoise_fv
! type, extends(forceBase) :: forceUserdef_fv
!   contains
!     procedure :: init_GForce => init_userdefv
! end type forceUserdef_fv

  ! ================= Update methods supported =======================
  type, extends(forceUpdt) :: shuffleupdt_fv
    contains
      procedure :: update_GForce => update_shufflefv
      procedure :: blend_GForce  => blend_shufflefv
  end type shuffleupdt_fv
! type, extends(forceUpdt) :: userupdt_fv
!   contains
!     procedure :: update_GForce => update_userupdtfv
! end type userupdt_fv

CONTAINS

  ! ===================================================================
  ! Forcing functions
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Null forcing
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine init_nullfv(this,solver,state)
    use gstate_mod
    use hd_mod
    use grid
    use mpivars
    implicit none

    class(forceNull_fv), intent   (in) :: this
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
      error stop "This solver does not support velocity forcing"
    end select
  end subroutine init_nullfv


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Forzado de ruido incompresible que cumple el no deslizamiento
  !! en las dos paredes, como la condición inicial cbnoise_v: F_W
  !! con las funciones de Chandrasekhar-Reid en
  !! x = (r-rint)/d - 1/2, d = rext-rint (W = dW/dr = 0 en las
  !! paredes), y F_Z con sin(n pi (r-rint)/d). Amplitudes al
  !! azar que decaen como F_W ~ k^-3 y F_Z ~ k^-2, con
  !! k^2 = l(l+1)/rm^2 + (lambda_n/d)^2 y rm el radio medio. Con
  !! m = 0 el coeficiente es real, y l = 0 queda afuera. Los números
  !! al azar se sacan para todos los lm en todas las tareas, así el
  !! ruido no depende de la cantidad de tareas. Se normaliza a
  !! <|f|^2> = f0 (normvec), y el estado del forzado es
  !! (F_Z, D_l F_W).
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !   f0    : energy of the forcing, <|f|^2> (see normvec)
  !   ldn   : minimum degree l
  !   lup   : maximum degree l
  !   nmin  : minimum Chandrasekhar-Reid harmonic
  !   nmax  : maximum Chandrasekhar-Reid harmonic
  subroutine init_cbnoisefv(this,solver,state)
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

    class(forceCbnoise_fv), intent  (in)      :: this
    class(EquationBase), intent(inout)        :: solver
    type   (GStateComp), intent(inout)        :: state(:)
    complex(kind=GP), pointer, dimension(:,:) :: C1
    complex(kind=GP)                          :: aw,az
    real   (kind=GP)                          :: f0
    real   (kind=GP)                          :: rm1,rmp,rmq,ll,d,rm,x
    real   (kind=GP)                          :: rcr(8)
    integer                                   :: ldn,lup,nmin,nmax
    integer                                   :: k,kk,lm
    logical                                   :: bret

    namelist/ cbnoise_fv / f0,ldn,lup,nmin,nmax

    call solver%workspace_%get_complex_tmp(C1,bret)

    select type (solver)
    class is (VelocityBase)

    ! Read parameters from a namelist in the input file
    if ( myrank .eq. 0 ) then
      open(1,file=solver%infile_,status='unknown',form="formatted")
      read(1,NML=cbnoise_fv)
      close(1)
    endif
    call mpi_bcast(f0    ,1,GC_REAL    ,0,MPI_COMM_WORLD,ierr)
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

    ! F_W in C1, F_Z in the state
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

    ! Normalize, and D_l F_W
    CALL normvec(C1,state(solver%VELOCITY)%ccomp,f0)
    CALL dlr(C1,state(solver%VELOCITY+1)%ccomp)

    class default
      error stop "This solver does not support velocity forcing"
    end select

    call solver%workspace_%free_complex_tmp(C1)
  end subroutine init_cbnoisefv


  ! ===================================================================
  ! Update methods
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Slowly evolving random phases. This update method
  !! requires randomnes in the generation of the forcing,
  !! i.e., it doesn't work with deterministic forcing as ABC.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine update_shufflefv(this, force, solver, state)
    use equationbase_mod
    use gmem
    use grid
    use mpivars
    use status
    use filefmt
    use commtypes
    use boundary
    implicit none

    class(shuffleupdt_fv), intent(inout)           :: this
    class     (forceBase), intent   (in)           :: force
    class  (EquationBase), intent(inout)           :: solver
    type     (GStateComp), intent(inout)           :: state(:)
    complex     (kind=GP), pointer, dimension(:,:)   :: C1
    real        (kind=GP), pointer, dimension(:,:,:) :: R1,R2,R3
    integer                                        :: lm,k
    logical                                        :: bret

    ! If not initialized, initialize the method
    if ( .not. this%binit_ ) then
      call solver%workspace_%get_complex_tmp(this%ftold_,bret)
      call solver%workspace_%get_complex_tmp(this%fpold_,bret)
      call solver%workspace_%get_complex_tmp(this%ftnew_,bret)
      call solver%workspace_%get_complex_tmp(this%fpnew_,bret)
      if ( stat .eq. 0 ) then ! Generate new forcing
         timef = fstep
      else                    ! Read previous forcing state
        write(ext, fmtext) tind
        call solver%workspace_%get_complex_tmp(C1,bret)
        call solver%workspace_%get_real_tmp(R1,bret)
        call solver%workspace_%get_real_tmp(R2,bret)
        call solver%workspace_%get_real_tmp(R3,bret)
        call io_read(1,solver%idir_,'fvrold',ext,solver%planio_,R1)
        call io_read(1,solver%idir_,'fvtold',ext,solver%planio_,R2)
        call io_read(1,solver%idir_,'fvpold',ext,solver%planio_,R3)
        call vec_to_torpol(R1,R2,R3,C1,this%ftold_)
        call dlr(C1,this%fpold_)
        call io_read(1,solver%idir_,'fvrnew',ext,solver%planio_,R1)
        call io_read(1,solver%idir_,'fvtnew',ext,solver%planio_,R2)
        call io_read(1,solver%idir_,'fvpnew',ext,solver%planio_,R3)
        call vec_to_torpol(R1,R2,R3,C1,this%ftnew_)
        call dlr(C1,this%fpnew_)
        call solver%workspace_%free_complex_tmp(C1)
        call solver%workspace_%free_real_tmp(R1)
        call solver%workspace_%free_real_tmp(R2)
        call solver%workspace_%free_real_tmp(R3)
        call gupdate_to(this%ftold_) ! Device copies (no-ops in host builds)
        call gupdate_to(this%fpold_)
        call gupdate_to(this%ftnew_)
        call gupdate_to(this%fpnew_)
      endif
      this%binit_ = .TRUE.
    endif

    select type (solver)
    class is (VelocityBase)
      ! Generate new forcing states when the correlation time is reached
      if (timef.eq.fstep) then
        ! Keeps a copy of the last forcing state (the host copies are
        ! refreshed first: the blends of the previous steps ran on the
        ! device copies in offload builds)
        call gupdate_from(state(solver%VELOCITY  )%ccomp)
        call gupdate_from(state(solver%VELOCITY+1)%ccomp)
        do k = 1,nrc
          do lm = lmsta,lmend
            this%ftold_(lm,k) = state(solver%VELOCITY  )%ccomp(lm,k)
            this%fpold_(lm,k) = state(solver%VELOCITY+1)%ccomp(lm,k)
          end do
        end do
        call force%init_GForce(solver,state)     ! Creates a new forcing
        do k = 1,nrc                     ! Copies the new forcing to fnew
          do lm = lmsta,lmend
            this%ftnew_(lm,k) = state(solver%VELOCITY  )%ccomp(lm,k)
            this%fpnew_(lm,k) = state(solver%VELOCITY+1)%ccomp(lm,k)
          end do
        end do
        ! Device copies of the old and new states for the blends of
        ! the next fstep steps (no-ops in host builds)
        call gupdate_to(this%ftold_)
        call gupdate_to(this%fpold_)
        call gupdate_to(this%ftnew_)
        call gupdate_to(this%fpnew_)
        this%changed_ = .true. ! Host copies of the state modified
      endif
    class default
      error stop "This solver does not support velocity forcing"
    end select

    ! If we just wrote binary files, we save the force state
    if ((timet.eq.0).and.(bench.eq.0)) then
      write(ext, fmtext) tind
      call solver%workspace_%get_complex_tmp(C1,bret)
      call solver%workspace_%get_real_tmp(R1,bret)
      call solver%workspace_%get_real_tmp(R2,bret)
      call solver%workspace_%get_real_tmp(R3,bret)
      call invDl(this%fpold_,C1)
      call torpol_to_vec(C1,this%ftold_,R1,R2,R3)
      call io_write(1,solver%odir_,'fvrold',ext,solver%planio_,R1)
      call io_write(1,solver%odir_,'fvtold',ext,solver%planio_,R2)
      call io_write(1,solver%odir_,'fvpold',ext,solver%planio_,R3)
      call invDl(this%fpnew_,C1)
      call torpol_to_vec(C1,this%ftnew_,R1,R2,R3)
      call io_write(1,solver%odir_,'fvrnew',ext,solver%planio_,R1)
      call io_write(1,solver%odir_,'fvtnew',ext,solver%planio_,R2)
      call io_write(1,solver%odir_,'fvpnew',ext,solver%planio_,R3)
      call solver%workspace_%free_complex_tmp(C1)
      call solver%workspace_%free_real_tmp(R1)
      call solver%workspace_%free_real_tmp(R2)
      call solver%workspace_%free_real_tmp(R3)
    endif

  end subroutine update_shufflefv


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Second pass of the shuffle update: slowly updates the
  !! forcing at every time step, f = (1-rmp).fold + rmp.fnew.
  !! The weight is 1/fstep right after a new state is generated
  !! (timef = fstep) and reaches 1 after fstep steps. In the
  !! step of the generation the blend is done on the host
  !! copies (uploaded by the main program with the rest of the
  !! state), in the other steps on the device copies (offload
  !! builds; the host copies are left stale).
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine blend_shufflefv(this, solver, state)
    use equationbase_mod
    use status
    implicit none

    class(shuffleupdt_fv), intent(inout)             :: this
    class  (EquationBase), intent(inout)             :: solver
    type     (GStateComp), intent(inout)             :: state(:)
    real(kind=GP)                                    :: rmp

    select type (solver)
    class is (VelocityBase)
      rmp = float(mod(timef,fstep)+1)/float(fstep)
      call blend_forcing(state(solver%VELOCITY  )%ccomp,this%ftold_, &
                         this%ftnew_,rmp,timef.ne.fstep)
      call blend_forcing(state(solver%VELOCITY+1)%ccomp,this%fpold_, &
                         this%fpnew_,rmp,timef.ne.fstep)
    class default
      error stop "This solver does not support velocity forcing"
    end select
  end subroutine blend_shufflefv

end module force_velocity
