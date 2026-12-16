! =====================================================================
! NAME       : heat_solver.f90
! DESCRIPTION: Ecuación del calor para un escalar T en la cáscara
!              rint < r < rext, advectado por una velocidad fija u:
!
!              dT/dt = -u.grad(T) + kappa Lap T + f
!
!              con el laplaciano escalar en (lm,r) (laplr),
!              d^2T/dr^2 + (2/r) dT/dr - l(l+1) T/r^2, y la advección
!              de advect3. Por ahora u es la rotación rígida alrededor
!              del eje z, u = omega r sin(theta) e_phi, armada en init
!              en la grilla. Al final de cada etapa, s_imposebc impone
!              la temperatura de las paredes.
!
!              State ordering is:
!                T
!
!              State sector ids are:
!                SCALAR
!
! REDONDITO, armado como hd_solver.f90.
!
! INPUT FILE : looks for a "&HEAT" namelist with:
!              fidir   : changes class binary input  dir (default: idir)
!              fodir   : changes class binary output dir (default: odir)
!              todir   : changes the class TXT output dir (default: '.')
!              kappa   : thermal diffusivity
!              omega   : velocidad angular de la rotación rígida u
!
!              and a "&scalbound" namelist with:
!              sbcint  : condición de borde en r = rint ('fixed')
!              sbcext  : condición de borde en r = rext ('fixed')
!              tint    : temperatura en r = rint
!              text    : temperatura en r = rext
! =====================================================================

module heat_mod
  use equationbase_mod
  use gstate_mod
  use boundary

  implicit none

  ! ================= Solver traits ===================================
  type, public  :: HeatTraits
    real(kind=GP) :: kappa = 0.0_GP  ! thermal diffusivity
    real(kind=GP) :: omega = 0.0_GP  ! angular velocity of u
  end type HeatTraits

  ! ================= Solver ==========================================
  ! Define class:
  type, extends(EquationBase) :: HeatSolver
    ! Member data:
    logical           :: binit_  = .false. ! is initialized?
    type (HeatTraits) :: traits_
    type  (BCPLAN)    :: splanbc_          ! scalar boundary plan
    integer           :: SCALAR            ! position of T in the state
    real(kind=GP), allocatable :: vr_(:,:,:),vt_(:,:,:),vp_(:,:,:) ! u in the grid
  CONTAINS
    procedure, public :: init          =>          init_impl ! init method
    procedure, public :: dudt          =>          dudt_impl ! RHS method
    procedure, public :: end_stage     =>     end_stage_impl ! RK stage correction
    procedure, public :: global        =>        global_impl ! Writes global qtys
    procedure, public :: state_size    =>    state_size_impl ! state size
    procedure, public :: get_sstate    =>    get_sstate_impl ! get state name list
    procedure, public :: Solver_ctor   =>    HeatSolver_ctor ! constructor
    final             :: HeatSolver_dtor
  end type HeatSolver

CONTAINS

  ! ===================================================================
  ! Solver initialization, this is where parameter files are read
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Subroutine to initialize the solver
  !! Reads the &HEAT and &scalbound namelists, sets up the
  !! boundary conditions, and sets sector indices
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine init_impl(this)
    use commtypes
    use status
    use fft
    use mpivars, only: ksta,kend
    use grid, only: nlat,nphi,theta,r
    class(HeatSolver), intent (inout) :: this

    ! Temporary data to read from namelists:
    character(len=15)  :: sbcint,sbcext
    real  (kind=GP)    :: kappa,omega,tint,text
    character(len=128) :: fidir,fodir,todir
    integer            :: ierr,i,j,k

    ! Required namelists:
    namelist / HEAT      / fidir,fodir,todir,kappa,omega
    namelist / scalbound / sbcint,sbcext,tint,text

    call MPI_COMM_SIZE(MPI_COMM_WORLD,this%nprocs_,ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD,this%myrank_,ierr)

    ! Get I/O and trait variables from input file:
    fidir = idir ! Set the default to status idir
    fodir = odir ! Set the default to status odir
    todir = '.'  ! Set the default to the current dir
    kappa = 0.0_GP
    omega = 0.0_GP
    if ( this%myrank_ .eq. 0 ) then
      open(1,file=this%infile_,status='unknown',form="formatted")
      read(1,NML=HEAT)
      close(1)
    endif
    call MPI_BCAST(fidir,128,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(fodir,128,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(todir,128,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(kappa,1  ,GC_REAL      ,0,MPI_COMM_WORLD,ierr)
    this%traits_%kappa = kappa

    ! Velocidad fija en la grilla: rotación rígida alrededor del eje z
    call MPI_BCAST(omega,1  ,GC_REAL      ,0,MPI_COMM_WORLD,ierr)
    this%traits_%omega = omega
    allocate(this%vr_(nlat,nphi,ksta:kend))
    allocate(this%vt_(nlat,nphi,ksta:kend))
    allocate(this%vp_(nlat,nphi,ksta:kend))
    do k = ksta,kend
       do j = 1,nphi
          do i = 1,nlat
             this%vr_(i,j,k) = 0.0_GP
             this%vt_(i,j,k) = 0.0_GP
             this%vp_(i,j,k) = omega*r(k)*sin(theta(i))
          end do
       end do
    end do

    ! Boundary conditions for the scalar, en rint y rext
    sbcint = ""; sbcext = ""
    tint = 0.0_GP; text = 0.0_GP
    if ( this%myrank_ .eq. 0 ) then
      open(1,file=this%infile_,status='unknown',form="formatted")
      read(1,NML=scalbound)
      close(1)
    endif
    call MPI_BCAST(sbcint,15,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(sbcext,15,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(tint  ,1 ,GC_REAL      ,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(text  ,1 ,GC_REAL      ,0,MPI_COMM_WORLD,ierr)
    call setup_bc(this%splanbc_,planfc,(/ sbcint,sbcext /),'s', &
                  (/ tint,text /))

    ! Set I/O from inputfile data:
    this%idir_  = fidir ! If present in &HEAT, replaces the class default idir
    this%odir_  = fodir ! If present in &HEAT, replaces the class default odir
    this%todir_ = todir ! If present in &HEAT, replaces the class default todir

    this%SCALAR = 1                          ! T is the only state member

    allocate(this%sstate_(this%state_size()))
    call this%get_sstate(this%sstate_)
    this%binit_ = .true.
  end subroutine init_impl

  ! ===================================================================
  ! Computation of RHS, the solver equations are defined here
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Function to compute RHS: -u.grad(T) + kappa Lap T + f. El
  !! laplaciano y la advección van en temporarios, porque el
  !! stepper pasa el mismo arreglo como uin y como dudt; las
  !! condiciones de borde se imponen en end_stage
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine dudt_impl(this, time, uin, uf, dt, dudt)
    use grid, only: nrc
    use mpivars
    use gdevice, only: gdev_active
    implicit none

    class(HeatSolver), intent(inout)            :: this
    real    (kind=GP), intent   (in)            :: time, dt
    type (GStateComp), intent(inout), target    :: uin(:),uf(:)
    type (GStateComp), intent(inout), target    :: dudt(:)
    complex (kind=GP), pointer, dimension(:,:)  :: tt,ft,dtt
    complex (kind=GP), pointer, dimension(:,:)  :: C1,C2
    real    (kind=GP)                           :: kappa
    integer                                     :: k,lm
    logical                                     :: bret

    if ( .not. this%binit_ ) then
      stop 'HeatSolver::dudt: Solver not initialized'
    endif

    kappa = this%traits_%kappa

    tt  => uin (this%SCALAR)%ccomp
    ft  => uf  (this%SCALAR)%ccomp
    dtt => dudt(this%SCALAR)%ccomp

    ! Laplaciano de T, en (lm,r)
    call this%workspace_%get_complex_tmp(C1,bret)
    call laplr(tt,C1)
    ! Advección -u.grad(T), en (lm,r), solo si hay velocidad: sin
    ! omega, advect3 haría cuatro transformadas para sumar cero. C2
    ! se pone en cero porque el temporario sale del pool sucio
    call this%workspace_%get_complex_tmp(C2,bret)
    if (this%traits_%omega /= 0.0_GP) then
       call advect3(this%vr_,this%vt_,this%vp_,tt,C2)
    else
       C2 = 0.0_GP
    end if

#if defined(GHOST_GPU)
!$omp target teams distribute parallel do collapse(2) if(target: gdev_active)
#else
!$omp parallel do private (lm)
#endif
    do k = 1,nrc
       do lm = lmsta,lmend
          dtt(lm,k) = kappa*C1(lm,k)+C2(lm,k)+ft(lm,k)
       end do
    end do

    call this%workspace_%free_complex_tmp(C1)
    call this%workspace_%free_complex_tmp(C2)
  end subroutine dudt_impl

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Al final de cada etapa: la temperatura de las paredes
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine end_stage_impl(this, uout, o, norder)
    implicit none

    class(HeatSolver), intent(inout)            :: this
    type (GStateComp), intent(inout), target    :: uout(:)
    integer          , intent   (in)            :: o, norder

    call s_imposebc(this%splanbc_,uout(this%SCALAR)%ccomp)
  end subroutine end_stage_impl

  ! ===================================================================
  ! Computation of global quantities
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Function to compute and write global quantities. Por
  !! ahora no calcula nada
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine global_impl(this, uin, uf, t)
    class(HeatSolver), intent(in)         :: this
    type (GStateComp), intent(in), target :: uin(:), uf(:)
    integer          , intent(in)         :: t
    return
  end subroutine global_impl


  ! ===================================================================
  ! Solver specific methods
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Constructor
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine HeatSolver_ctor(this, infile, workspace, plan)
    use iovar
    class(HeatSolver), intent(inout)         :: this
    type(GWorkspace) , intent(inout), target :: workspace
    type(ioplan)     , intent(inout), target :: plan
    character(len=*) , intent   (in)         :: infile
    this%infile_    =  infile    ! input file
    this%workspace_ => workspace
    this%planio_    => plan
    call this%init()
  end subroutine HeatSolver_ctor


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Destructor
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine HeatSolver_dtor(this)
    type(HeatSolver), intent(inout) :: this
    if (associated(this%workspace_)) nullify(this%workspace_)
    if (associated(this%planio_))    nullify(this%planio_)
    if (allocated(this%sstate_))     deallocate(this%sstate_)
    if (allocated(this%vr_))         deallocate(this%vr_)
    if (allocated(this%vt_))         deallocate(this%vt_)
    if (allocated(this%vp_))         deallocate(this%vp_)
  end subroutine HeatSolver_dtor


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Get state variable names
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine get_sstate_impl(this, sstate)
    class(HeatSolver), intent   (in) :: this
    character (len=8), intent(inout) :: sstate(:)
    sstate(this%SCALAR) = 'T'
  end subroutine get_sstate_impl


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Function to compute number of state members (equations)
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  PURE function state_size_impl(this) result(num)
    class(HeatSolver), intent(in) :: this
    integer                       :: num
    num = 1                       ! T
  end function state_size_impl

end module heat_mod
