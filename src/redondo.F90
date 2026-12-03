!=================================================================
      PROGRAM REDONDO
!=================================================================
! SPECTER code: Special PEriodic Continuation Turbulence solvER
!
! SPECTER performs numerical integration for a set of PDEs usually
! found in fluid dynamics. A pseudo-spectral method is used to
! compute spatial derivatives, coupled with an adjustable order
! Runge-Kutta time stepping. When non-periodic directions are
! specified, it utilizes FC-Gram continuations to compute Fourier
! transforms with minimal overhead and considerable accuracy.
! To compile, you need the FFTW and MPI libraries installed on
! your system. More info in the attached README file or in 
! https://github.com/mfontanaar/SPECTER.
!
! REDONDITO: SPECTER llevado a la cáscara esférica rint < r < rext. En
! (theta,phi) las transformadas son de SHTns, y FC-Gram queda solo en r,
! que hace el papel de la z de SPECTER.
!
! Notation: index 'lm' moves in the (l,m) modes of SHTns
!           index 'k' moves in the 'r' direction (the states are in (lm,r))
!
! Solvers (chosen at run time with &pdes):
!           HD         Hydrodynamic solver
!           HEAT       Heat equation for a scalar
!
! 2019 Mauro Fontana
!      Department of Physics,
!      Facultad de Ciencias Exactas y Naturales.
!      Universidad de Buenos Aires.
!      e-mail: mfontana@df.uba.ar
!
! Feb 2020: Initial release.
! Jul 2021: Added MHD support.
! Oct 2026: Ported to the GHOST new paradigm.
! Dic 2026: REDONDITO, en la cáscara esférica.
!
! References:
! - Fontana M, Bruno OP, Mininni PD, Dmitruk P; Comp. Phys. Comm. 256,
!     107482 (2020) -HD,BOUSS-
! - Fontana M, Mininni PD, Bruno OP, Dmitruk P; arXiv: 2107.07077 (2021) -MHD-
! - Rosenberg DL, Mininni PD, Reddy R, Pouquet A.; Atmosphere 11, 178 (2020)
! - Mininni PD, Rosenberg DL, Reddy R, Pouquet A.; P. Comp. 37, 123 (2011)
! - Bruno OP, Lyon M; Jour. Comp. Phys. 229, 2009 (2010)
!
! Modules
      USE commtypes
      USE filefmt
      USE iovar
      USE fft
      USE fcgram
      USE kes
      USE threads
      USE boxsize
      USE status
      USE gtimer
      USE ic_factory
      USE force_factory
      USE equation_factory
      USE stepper_factory
      USE gdevice
      USE gmem

      IMPLICIT NONE

      TYPE(GStateComp) , ALLOCATABLE, TARGET :: field(:), field_nxt(:), force(:)
      TYPE(GWorkspace) ,              TARGET :: workspace

!
! Book keeping variables, options holders and clocks
      INTEGER :: t
      INTEGER :: num_components
      INTEGER :: ihcpu1,ihcpu2
      INTEGER :: ihomp1,ihomp2
      INTEGER :: ihwtm1,ihwtm2

      CLASS(EquationBase), ALLOCATABLE, TARGET :: fluid
      CLASS(GStepperBase), ALLOCATABLE         :: stepper
      CLASS(icChain)     , ALLOCATABLE         :: iclist(:)
      CLASS(forceChain)  , ALLOCATABLE         :: forcemethod(:)

      TYPE(IOPLAN), TARGET :: planio

      LOGICAL              :: bbenchexist
      LOGICAL              :: fstatic

! Initializes the MPI and I/O libraries
      CALL MPI_INIT_THREAD(MPI_THREAD_FUNNELED,provided,ierr)
      CALL MPI_COMM_SIZE(MPI_COMM_WORLD,nprocs,ierr)
      CALL MPI_COMM_RANK(MPI_COMM_WORLD,myrank,ierr)

! Initializes the grid and the FC-Gram continuation (&grid, see
! pseudo/pseudospec_mod.f90). This must be done early to have nlm, nlat, nphi, nrc.
      CALL grid_init('parameter.inp')

! Binds this MPI task to a GPU in offload builds (no-op otherwise).
! SPECTER assumes the number of MPI tasks per node is a multiple of the
! number of GPUs per node; the user must ensure this condition.
      CALL device_init(myrank)

! Create partitions across tasks
     CALL range(1,nlm,nprocs,myrank,lmsta,lmend)
     CALL range(1,nrc,nprocs,myrank,ksta,kend)
! Initialize array IO
     CALL io_init(myrank,(/nlat,nphi,nr/),ksta,kend,planio)

! Reads the namelist 'status' on the external file 'parameter.inp'
! (see pdes/status_mod.f90)
      CALL status_init ('parameter.inp')

! PDE solver (&pdes, see pdes/equation_factory.f90) and the pool of
! temporary arrays, sized for it      
      fluid = init_pdes_from_file('parameter.inp')
      CALL workspace%initialize_pool(NUMTMPREAL,NUMTMPCOMP)
      CALL workspace%init_host_entries(NUMTMPHREAL,NUMTMPHCOMP)

!
! Box size and grids (see pseudo/pseudospec_mod.f90)
      CALL box_init('parameter.inp')

 ! Initializes the FFT library. This must be done at
 ! this stage as it requires the variable "bench" to
 ! be properly initialized.
 ! Use FFTW_ESTIMATE or FFTW_MEASURE in short runs
 ! Use FFTW_PATIENT or FFTW_EXHAUSTIVE in long runs
 ! FFTW 2.x only supports FFTW_ESTIMATE or FFTW_MEASURE

      nth = 1
!$    nth = omp_get_max_threads()
!$    CALL fftp3d_init_threads(ierr)
      IF (bench.eq.2) THEN
         CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
         CALL GTStart(ihcpu2,GT_CPUTIME)
         CALL GTStart(ihomp2,GT_OMPTIME)
         CALL GTStart(ihwtm2,GT_WTIME)
      ENDIF

      CALL fcgram_create_plan(planfc, (/nlat,nphi,nrc/), Cr, &
                              or, r(2)-r(1), &
                              tdir, FFTW_ESTIMATE, lmax)
! Device copy of the FC-Gram table in r (no-op in CPU builds)
      IF (ALLOCATED(planfc%r%dir)) THEN
         CALL gdev_alloc(C_LOC(planfc%r%dir),INT(SIZE(planfc%r%dir),C_SIZE_T)* &
                         INT(STORAGE_SIZE(planfc%r%dir)/8,C_SIZE_T))
         CALL gdev_update_to(C_LOC(planfc%r%dir),INT(SIZE(planfc%r%dir),C_SIZE_T)* &
                             INT(STORAGE_SIZE(planfc%r%dir)/8,C_SIZE_T))
      ENDIF
      IF (bench.eq.2) THEN
         CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
         CALL GTStop(ihcpu2)
         CALL GTStop(ihomp2)
         CALL GTStop(ihwtm2)
      ENDIF

! Solver construction (reads its namelists and sets up the boundary
! conditions, see boundary/boundary_mod.f90; it needs the FC-Gram plan)
      CALL fluid%Solver_ctor('parameter.inp',workspace,planio)

      num_components = fluid%state_size()
      CALL GState_alloc(field    , num_components)
      CALL GState_alloc(field_nxt, num_components)
      CALL GState_alloc(force    , num_components)

! Initial conditions (see ic/ic_factory.f90)
      iclist = init_ic_from_file('parameter.inp')

! Forcing (see force/force_factory.f90)
      forcemethod = init_forcing_from_file('parameter.inp',workspace)

! If stat=0 we start a new run, and if stat.ne.0 a previous run is
! continued: only the counters depend on stat (the initial conditions
! are set below by the list iclist)
 IC : IF (stat.eq.0) THEN
      ini = 1
      tind = 0                          ! index for the binaries
      timet = tstep
      timec = cstep
      timef = 0
      ELSE
! If stat.ne.0 a previous run is continued
      ini = int((stat-1)*tstep) + 1
      tind = int(stat)
      timet = 0
      timec = int(modulo(float(ini-1),float(cstep)))
      timef = int(modulo(float(ini-1),float(fstep)))
      ENDIF IC

! Initial conditions for the fields (iclist in &initial_conditions);
! field_nxt is the state that is advanced and written
      CALL init_allstates(iclist,fluid,field)
! REDONDITO: end_stage imposes the boundary conditions on the initial
! conditions and leaves the auxiliary arrays of the solver (W in HD)
! ready for the first output
      CALL fluid%end_stage(field,1,1)
      CALL GState_update_to(field)        ! Device copies (no-op in host builds).
      CALL GState_copy(field_nxt,field)

      CALL init_forcing(forcemethod,fluid,force)
      CALL GState_update_to(force)
      CALL fluid%sync_device()            ! Auxiliary arrays of the solver (if any).
      fstatic = forcing_is_static(forcemethod)

! Sets up the time stepper (&stepper, see steppers/stepper_factory.f90)
      CALL build_stepper_from_file('parameter.inp',stepper,workspace,fluid)

!
! Time integration scheme starts here. In offload builds the fields are
! worked on the device inside the time step (gdev_active set) and on
! their host copies elsewhere (for I/O and diagnostics): the host copies
! of the fields are refreshed before any output, and those of the
! auxiliary arrays of the solver before writing the fields; the forcing,
! which is computed on the host, is
! copied to the device in the steps in which it changes. If we are doing
! a benchmark, we measure cputime before starting.

      IF (bench.eq.1) THEN
         CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
         CALL GTStart(ihcpu1,GT_CPUTIME)
         CALL GTStart(ihomp1,GT_OMPTIME)
         CALL GTStart(ihwtm1,GT_WTIME)
! Must reset FFT internal timers after initialization:
         comtime = 0.0D0
         ffttime = 0.0D0
         tratime = 0.0D0
      ENDIF


 RK : DO t = ini,step
! Refreshes the host copies of the fields if any output is due
         IF (((timet.eq.tstep).or.(timec.eq.cstep)).and.(bench.eq.0)) THEN
            CALL GState_update_from(field_nxt)
         ENDIF

! Every 'tstep' steps, stores the fields
! in binary files (with the auxiliary arrays of the solver,
! which are brought to the host only here)
 BIN:    IF ((timet.eq.tstep).and.(bench.eq.0)) THEN
            timet = 0
            tind = tind+1
            CALL fluid%sync_host()
            CALL fluid%write_states(field_nxt,planio)
         ENDIF BIN

! Every 'cstep' steps, generates external files
! with global quantities.

         IF ((timec.eq.cstep).and.(bench.eq.0)) THEN
            timec = 0
            IF (.not.fstatic) CALL GState_update_from(force)
            CALL fluid%global(field_nxt,force,t)
         ENDIF

! Forcing update (nothing to do for a constant forcing)
         CALL update_forcing(forcemethod,fluid,force)
         IF (forcing_changed(forcemethod)) CALL GState_update_to(force)

! Time step (GHOST Canuto stepper): field keeps the state at the
! beginning of the step and field_nxt is advanced
         gdev_active = .TRUE.
         CALL GState_copy(field,field_nxt)
         CALL stepper%gstep((t-1)*dt,field,force,dt,field_nxt)
         gdev_active = .FALSE.

         timet = timet+1
         timec = timec+1
      END DO RK
!
! End of Runge-Kutta

! Computes the benchmark
      IF (bench.gt.0) THEN
         CALL MPI_BARRIER(MPI_COMM_WORLD,ierr)
         CALL GTStop(ihcpu1)
         CALL GTStop(ihomp1)
         CALL GTStop(ihwtm1)
         IF (myrank.eq.0) THEN
            INQUIRE( file='benchmark.txt', exist=bbenchexist )
            OPEN(1,file='benchmark.txt',position='append')
            IF ( .NOT. bbenchexist ) THEN
               WRITE(1,*) &
	       '# nlat nphi nrc nsteps nprocs nth TCPU TOMP TWTIME TFFT TTRA TCOM',&
           'TCONT TNEU TROB TTOT'
            ENDIF
            WRITE(1,*) nlat,nphi,nrc,(step-ini+1),nprocs,nth, &
                       GTGetTime(ihcpu1)/(step-ini+1),   &
                       GTGetTime(ihomp1)/(step-ini+1),   &
                       GTGetTime(ihwtm1)/(step-ini+1),   &
                       ffttime/(step-ini+1), tratime/(step-ini+1), &
                       comtime/(step-ini+1), conttime/(step-ini+1),&
                       neutime/(step-ini+1), robtime/(step-ini+1), &
                       tottime/(step-ini+1)
            IF (bench.eq.2) THEN
               WRITE(1,*) 'FFTW: Create_plan = ',      &
                       GTGetTime(ihcpu2)/(step-ini+1), &
                       GTGetTime(ihomp2)/(step-ini+1), &
                       GTGetTime(ihwtm2)/(step-ini+1)
            ENDIF
            CLOSE(1)
         ENDIF
      ENDIF

! Peak usage of the pool of temporary arrays
      CALL workspace%report_peaks()

      CALL MPI_FINALIZE(ierr)

      CALL GTFree(ihcpu1)
      CALL GTFree(ihomp1)
      CALL GTFree(ihwtm1)
      CALL GTFree(ihcpu2)
      CALL GTFree(ihomp2)
      CALL GTFree(ihwtm2)

      IF (ALLOCATED(planfc%r%dir)) CALL gdev_free(C_LOC(planfc%r%dir))
      CALL fcgram_destroy_plan(planfc)

      CALL GState_dealloc(field)
      CALL GState_dealloc(field_nxt)
      CALL GState_dealloc(force)

      CALL gfree( theta )
      CALL gfree( phi )
      CALL gfree( r )
      CALL gfree( kr )
      CALL gfree( ell )
      CALL gfree( emm )
      DEALLOCATE( rwgt )

      END PROGRAM REDONDO
