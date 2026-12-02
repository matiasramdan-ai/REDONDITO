!=================================================================
! Prueba del solver HEAT (ecuación del calor para T) en la cáscara
! 0.5 < r < 1.5, con lmax = 7, nz = 64 y FC-Gram en r (C = 25,
! d = 5, tablas de SPECTER), kappa = 1 y el stepper de Canuto de
! orden 4 con dt = 1e-4. Dos casos, cada uno con su solver:
!   1. T = 0 en las dos paredes y T = sin(pi (r-r1)/d) en los l = 2:
!      entre t = 0.8 y t = 1 ya domina el modo más lento, y la tasa
!      de decaimiento de max|T| es su k**2. Tiene que coincidir con
!      el autovalor del laplaciano escalar discreto (calculado aparte
!      en Python con N = nz-Cz = 39) salvo el redondeo; la diferencia
!      con el exacto (el mismo que el de Z) es el truncado radial.
!   2. T = 1 en rint y T = 0 en rext, desde T = 0 hasta t = 2: el
!      estado de conducción, T = (1/r - 1/r2)/(1/r1 - 1/r2), solo en
!      l = 0; los demás modos quedan en cero.
!   3. Paredes aislantes (dT/dr = 0 en las dos) y T = cos(pi (r-r1)/d)
!      en los l = 2: la tasa entre t = 2 y t = 2.5, contra el autovalor
!      discreto con las paredes atadas al interior como en s_imposebc
!      (Python, N = 39) y el exacto (con funciones de Bessel).
! Corre con cualquier cantidad de tareas y tiene que dar lo mismo.
!=================================================================

      PROGRAM prueba_calor
      USE fprecision
      USE commtypes
      USE mpivars
      USE fcgram
      USE fft
      USE grid
      USE boxsize
      USE kes
      USE var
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
! k**2 del modo más lento con l = 2: discreto (N = 39) y exacto, con
! T = 0 en las paredes (kdis, kexa) y con paredes aislantes (fdis, fexa)
      REAL(KIND=GP), PARAMETER :: kdis = 16.332333259731_GP
      REAL(KIND=GP), PARAMETER :: kexa = 16.332284615248_GP
      REAL(KIND=GP), PARAMETER :: fdis = 4.847538679836_GP
      REAL(KIND=GP), PARAMETER :: fexa = 4.847683973354_GP
      REAL(KIND=GP), PARAMETER :: dt = 1.0e-4_GP
      CLASS(EquationBase), ALLOCATABLE, TARGET :: fluid
      TYPE(GWorkspace), TARGET :: ws
      TYPE(IOPLAN), TARGET :: planio
      REAL(KIND=GP) :: res(2)

      CALL MPI_INIT(ierr)
      CALL MPI_COMM_SIZE(MPI_COMM_WORLD,nprocs,ierr)
      CALL MPI_COMM_RANK(MPI_COMM_WORLD,myrank,ierr)
      CALL namelist(0.0_GP,'fixed')
      CALL grid_init('prueba.inp')
      CALL range(1,nlm,nprocs,myrank,lmsta,lmend)
      CALL range(1,nz,nprocs,myrank,ksta,kend)
      CALL io_init(myrank,(/nlat,nphi,nz-Cz/),ksta,kend,planio)
      fluid = init_pdes_from_file('prueba.inp')   ! fija el tamaño del pool
      CALL ws%initialize_pool(NUMTMPREAL,NUMTMPCOMP)
      CALL box_init('prueba.inp')
      CALL fcgram_create_plan(planfc,(/nlat,nphi,nz/),(/0,0,Cz/), &
               (/0,0,oz/),(/1.0_GP,1.0_GP,z(2)-z(1)/),tdir, &
               FFTW_ESTIMATE,lmax)

      IF (myrank.eq.0) PRINT*, 'tareas:', nprocs, '  lmax =', lmax, &
                               '  nz =', nz
      CALL corre(1,res)
      IF (myrank.eq.0) THEN
         PRINT '(3X,A,F17.12)', 'k**2 del modo más lento con l = 2 :',res(1)
         PRINT '(3X,A,ES9.2,A,ES9.2)', 'contra el discreto:',      &
               ABS(res(1)-kdis)/kdis,'   contra el exacto:',       &
               ABS(res(1)-kexa)/kexa
      ENDIF
      CALL corre(2,res)
      IF (myrank.eq.0) THEN
         PRINT '(3X,A,ES9.2,A,ES9.2)', 'conducción, error en T(r):', &
               res(1),'   modos con l > 0:',res(2)
      ENDIF
      CALL corre(3,res)
      IF (myrank.eq.0) THEN
         PRINT '(3X,A,F17.12)', 'paredes aislantes, k**2 con l = 2:',res(1)
         PRINT '(3X,A,ES9.2,A,ES9.2)', 'contra el discreto:',      &
               ABS(res(1)-fdis)/fdis,'   contra el exacto:',       &
               ABS(res(1)-fexa)/fexa
      ENDIF
      CALL terminar()
      CALL MPI_FINALIZE(ierr)

      CONTAINS

! Arma el solver y el stepper del caso, lo corre y devuelve k**2
! (casos 1 y 3) o los errores de la conducción (caso 2)
      SUBROUTINE corre(caso,res)
      INTEGER, INTENT(IN) :: caso
      REAL(KIND=GP), INTENT(OUT) :: res(2)
      CLASS(EquationBase), ALLOCATABLE, TARGET :: sol
      CLASS(GStepperBase), ALLOCATABLE :: stepper
      TYPE(GStateComp), ALLOCATABLE :: field(:),field_nxt(:),force(:)
      REAL(KIND=GP) :: n1,n2,t1,t2,r1,r2,te,loc(2)
      INTEGER :: nstep,i1,t,lm,k,n

      IF (caso.eq.1) CALL namelist(0.0_GP,'fixed')
      IF (caso.eq.2) CALL namelist(1.0_GP,'fixed')
      IF (caso.eq.3) CALL namelist(0.0_GP,'flux')
      sol = init_pdes_from_file('prueba.inp')
      CALL sol%Solver_ctor('prueba.inp',ws,planio)
      CALL GState_alloc(field,sol%state_size())
      CALL GState_alloc(field_nxt,sol%state_size())
      CALL GState_alloc(force,sol%state_size())
      CALL build_stepper_from_file('prueba.inp',stepper,ws,sol)
      n = nz-Cz
      r1 = z(1)
      r2 = z(n)
      DO k = 1,nz
         DO lm = lmsta,lmend
            force(1)%ccomp(lm,k) = 0.0_GP
            field(1)%ccomp(lm,k) = 0.0_GP
            IF ((caso.eq.1).AND.(ell(lm).eq.2)) &
               field(1)%ccomp(lm,k) = SIN(pi*(z(k)-r1)/(r2-r1))
            IF ((caso.eq.3).AND.(ell(lm).eq.2)) &
               field(1)%ccomp(lm,k) = COS(pi*(z(k)-r1)/(r2-r1))
         END DO
      END DO
      CALL sol%end_stage(field,1,1)
      CALL GState_copy(field_nxt,field)
      t1 = 0.8_GP
      t2 = 1.0_GP
      IF (caso.eq.2) t2 = 2.0_GP
      IF (caso.eq.3) THEN
         t1 = 2.0_GP
         t2 = 2.5_GP
      ENDIF
      nstep = NINT(t2/dt)
      i1 = NINT(t1/dt)
      DO t = 1,nstep
         CALL GState_copy(field,field_nxt)
         CALL stepper%gstep((t-1)*dt,field,force,dt,field_nxt)
         IF ((caso.ne.2).AND.(t.eq.i1)) CALL maxl2(field_nxt,n1)
      END DO
      res = 0.0_GP
      IF (caso.ne.2) THEN
         CALL maxl2(field_nxt,n2)
         res(1) = LOG(n1/n2)/(t2-t1)
      ELSE
         loc = 0.0_GP
         DO lm = lmsta,lmend
            DO k = 1,n
               IF (ell(lm).eq.0) THEN
                  te = SQRT(4*pi)*(1/z(k)-1/r2)/(1/r1-1/r2)
                  loc(1) = MAX(loc(1),ABS(field_nxt(1)%ccomp(lm,k)-te)/ &
                               SQRT(4*pi))
               ELSE
                  loc(2) = MAX(loc(2),ABS(field_nxt(1)%ccomp(lm,k)))
               ENDIF
            END DO
         END DO
         CALL MPI_ALLREDUCE(loc,res,2,GC_REAL,MPI_MAX,MPI_COMM_WORLD,ierr)
      ENDIF
      END SUBROUTINE corre

! max|T| en los modos con l = 2, en los puntos físicos
      SUBROUTINE maxl2(f,m)
      TYPE(GStateComp), INTENT(IN) :: f(:)
      REAL(KIND=GP), INTENT(OUT) :: m
      REAL(KIND=GP) :: l
      INTEGER :: lm
      l = 0.0_GP
      DO lm = lmsta,lmend
         IF (ell(lm).eq.2) l = MAX(l,MAXVAL(ABS(f(1)%ccomp(lm,1:nz-Cz))))
      END DO
      CALL MPI_ALLREDUCE(l,m,1,GC_REAL,MPI_MAX,MPI_COMM_WORLD,ierr)
      END SUBROUTINE maxl2

! La namelist, con la temperatura de la pared interna tin y el tipo
! de las dos paredes
      SUBROUTINE namelist(tin,bc)
      REAL(KIND=GP), INTENT(IN) :: tin
      CHARACTER(len=*), INTENT(IN) :: bc
      IF (myrank.eq.0) THEN
         OPEN(1,FILE='prueba.inp',ACTION='write')
         WRITE(1,'(A)') '&grid lmax = 7, nz = 64, Cz = 25, oz = 5 /'
         WRITE(1,'(A)') '&boxparams rint = 0.5, rext = 1.5 /'
         WRITE(1,'(A)') "&pdes solver = 'HEAT' /"
         WRITE(1,'(A)') '&HEAT kappa = 1.0 /'
         WRITE(1,'(5A,F4.1,A)') "&scalbound sbcint = '",bc, &
               "', sbcext = '",bc,"', tint = ",tin,", text = 0.0 /"
         WRITE(1,'(A)') "&stepper sname = 'TRADITIONAL', norder = 4 /"
         CLOSE(1)
      ENDIF
      CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
      END SUBROUTINE namelist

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

      END PROGRAM prueba_calor
