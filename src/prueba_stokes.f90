!=================================================================
! Prueba del solver HD en la cáscara 0.5 < r < 1.5, con lmax = 7,
! nz = 64 y FC-Gram en r (C = 25, d = 5, tablas de SPECTER), nu = 1
! y el stepper de Canuto de orden 4 con dt = 1e-4. Arranca de
!   Z = sin(pi (r-r1))   y   W = (r-r1)**2 (r2-r)**2
! en los lm con l = 2, sin forzado, y avanza con dudt y end_stage
! del solver. Entre t = 0.8 y t = 1 ya domina el modo más lento, y
! la tasa de decaimiento de max|Z| y de max|phi| es su k**2: tiene
! que coincidir con el autovalor de los operadores discretos
! (calculado aparte en Python, cuentas/scripts/
! comparacion_operadores.py, con N = nz-Cz = 39) salvo el redondeo.
! La diferencia con el k**2 exacto es el truncado radial.
! Corre con cualquier cantidad de tareas y tiene que dar lo mismo.
!=================================================================

      PROGRAM prueba_stokes
      USE fprecision
      USE commtypes
      USE mpivars
      USE fcgram
      USE fft
      USE grid
      USE boxsize
      USE kes
      USE iovar
      USE class_GWorkspace3D
      USE gstate_mod
      USE equationbase_mod
      USE equation_factory
      USE gstepperbase_mod
      USE stepper_factory
      IMPLICIT NONE

      CHARACTER(len=*), PARAMETER :: tdir = &
               '/home/mramdan/Doctorado/REDONDO/SPECTER/tables'
! k**2 de los operadores discretos (N = 39) y exactos, Z y W
      REAL(KIND=GP), PARAMETER :: kdis(2) = (/ 16.332305198215_GP, &
                                               36.536296535750_GP /)
      REAL(KIND=GP), PARAMETER :: kexa(2) = (/ 16.332284615248_GP, &
                                               36.534130321386_GP /)
      REAL(KIND=GP), PARAMETER :: dt = 1.0e-4_GP
      REAL(KIND=GP), PARAMETER :: t1 = 0.8_GP, t2 = 1.0_GP
      CHARACTER(len=1), PARAMETER :: nom(2) = (/ 'Z','W' /)
      CLASS(EquationBase), ALLOCATABLE, TARGET :: fluid
      CLASS(GStepperBase), ALLOCATABLE :: stepper
      TYPE(GWorkspace), TARGET :: ws
      TYPE(IOPLAN), TARGET :: planio
      TYPE(GStateComp), ALLOCATABLE :: field(:),field_nxt(:),force(:)
      REAL(KIND=GP) :: n1(2),n2(2),k2(2),r1,r2,pi
      INTEGER :: nstep,i1,t,lm,k,n,i

      CALL MPI_INIT(ierr)
      CALL MPI_COMM_SIZE(MPI_COMM_WORLD,nprocs,ierr)
      CALL MPI_COMM_RANK(MPI_COMM_WORLD,myrank,ierr)
      CALL iniciar(7,64)
      CALL fluid%Solver_ctor('prueba.inp',ws,planio)
      CALL GState_alloc(field,fluid%state_size())
      CALL GState_alloc(field_nxt,fluid%state_size())
      CALL GState_alloc(force,fluid%state_size())
      CALL build_stepper_from_file('prueba.inp',stepper,ws,fluid)

! Condiciones iniciales: W va a field_nxt(1) solo para calcular
! phi = D_l W; end_stage pone Z = 0 en las paredes y arma W
      n = nz-Cz
      r1 = z(1)
      r2 = z(n)
      pi = 4*ATAN(1.0_GP)
      DO k = 1,nz
         DO lm = lmsta,lmend
            force(1)%ccomp(lm,k) = 0.0_GP
            force(2)%ccomp(lm,k) = 0.0_GP
            field(1)%ccomp(lm,k) = 0.0_GP
            field_nxt(1)%ccomp(lm,k) = 0.0_GP
            IF (ell(lm).eq.2) THEN
               field(1)%ccomp(lm,k) = SIN(pi*(z(k)-r1))
               field_nxt(1)%ccomp(lm,k) = (z(k)-r1)**2*(r2-z(k))**2
            ENDIF
         END DO
      END DO
      CALL dlr(field_nxt(1)%ccomp,field(2)%ccomp)
      CALL fluid%end_stage(field,1,1)
      CALL GState_copy(field_nxt,field)

! Avanza como el programa principal y mide en t1 y en t2
      nstep = NINT(t2/dt)
      i1 = NINT(t1/dt)
      DO t = 1,nstep
         CALL GState_copy(field,field_nxt)
         CALL stepper%gstep((t-1)*dt,field,force,dt,field_nxt)
         IF (t.eq.i1) CALL normas(field_nxt,n1)
      END DO
      CALL normas(field_nxt,n2)
      k2 = LOG(n1/n2)/(t2-t1)

      IF (myrank.eq.0) THEN
         PRINT*, 'tareas:', nprocs, '  lmax =', lmax, '  nz =', nz
         PRINT*, 'k**2 del modo más lento con l = 2, y su diferencia', &
                 ' relativa con el discreto y con el exacto:'
         DO i = 1,2
            PRINT '(3X,A,A,F17.12,A,ES9.2,A,ES9.2)', nom(i), &
                  ' :',k2(i),'   discreto:',ABS(k2(i)-kdis(i))/kdis(i), &
                  '   exacto:',ABS(k2(i)-kexa(i))/kexa(i)
         END DO
      ENDIF
      CALL terminar()
      CALL MPI_FINALIZE(ierr)

      CONTAINS

! max|Z| y max|phi| en los puntos físicos, de todas las tareas
      SUBROUTINE normas(f,nn)
      TYPE(GStateComp), INTENT(IN) :: f(:)
      REAL(KIND=GP), INTENT(OUT) :: nn(2)
      REAL(KIND=GP) :: loc(2)
      loc(1) = MAXVAL(ABS(f(1)%ccomp(:,1:nz-Cz)))
      loc(2) = MAXVAL(ABS(f(2)%ccomp(:,1:nz-Cz)))
      CALL MPI_ALLREDUCE(loc,nn,2,GC_REAL,MPI_MAX,MPI_COMM_WORLD,ierr)
      END SUBROUTINE normas

! La namelist, la grilla, el plan, el pool y el solver
      SUBROUTINE iniciar(lm0,nz0)
      INTEGER, INTENT(IN) :: lm0,nz0
      IF (myrank.eq.0) THEN
         OPEN(1,FILE='prueba.inp',ACTION='write')
         WRITE(1,'(A,I0,A,I0,A)') '&grid lmax = ',lm0,', nz = ',nz0, &
                                  ', Cz = 25, oz = 5 /'
         WRITE(1,'(A)') '&boxparams rint = 0.5, rext = 1.5 /'
         WRITE(1,'(A)') "&pdes solver = 'HD' /"
         WRITE(1,'(A)') '&HD nu = 1.0 /'
         WRITE(1,'(A)') "&velbound vbcint = 'noslip', vbcext = 'noslip' /"
         WRITE(1,'(A)') "&stepper sname = 'TRADITIONAL', norder = 4 /"
         CLOSE(1)
      ENDIF
      CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
      CALL grid_init('prueba.inp')
      CALL range(1,nlm,nprocs,myrank,lmsta,lmend)
      CALL range(1,nz,nprocs,myrank,ksta,kend)
      CALL io_init(myrank,(/nlat,nphi,nz-Cz/),ksta,kend,planio)
      fluid = init_pdes_from_file('prueba.inp')
      CALL ws%initialize_pool(7,10)
      CALL box_init('prueba.inp')
      CALL fcgram_create_plan(planfc,(/nlat,nphi,nz/),(/0,0,Cz/), &
               (/0,0,oz/),(/1.0_GP,1.0_GP,z(2)-z(1)/),tdir, &
               FFTW_ESTIMATE,lmax)
      END SUBROUTINE iniciar

! Borra la namelist y las grillas que escribe box_init
      SUBROUTINE terminar()
      CHARACTER(len=10), PARAMETER :: arch(4) = (/ 'prueba.inp', &
               'theta.txt ','phi.txt   ','z.txt     ' /)
      INTEGER :: i
      IF (myrank.eq.0) THEN
         DO i = 1,4
            OPEN(1,FILE=TRIM(arch(i)))
            CLOSE(1,STATUS='delete')
         END DO
      ENDIF
      END SUBROUTINE terminar

      END PROGRAM prueba_stokes
