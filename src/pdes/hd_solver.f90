! =====================================================================
! NAME       : hd_solver.f90
! DESCRIPTION: Solver HD incompresible en la cáscara rint < r < rext,
!              con la velocidad en los potenciales de MagIC,
!              u = curl curl (W e_r) + curl (Z e_r). Por ahora solo
!              la parte lineal:
!
!              dZ/dt   = nu D_l Z
!              dphi/dt = nu D_l phi ,   phi = D_l W
!
!              con D_l = d^2/dr^2 - l(l+1)/r^2. Al final de cada
!              etapa, v_imposebc_fast impone el no deslizamiento y deja W
!              en pol_.
!
!              State ordering is:
!                Z, phi
!
!              State sector ids are:
!                VELOCITY (VELOCITY+1)
!
! SPECTER version of GHOST's hd_solver.f90 (new_paradigm branch),
! llevada a la cáscara.
!
! INPUT FILE : looks for a "&HD" namelist with:
!              fidir   : changes class binary input  dir (default: idir)
!              fodir   : changes class binary output dir (default: odir)
!              todir   : changes the class TXT output dir (default: '.')
!              nu      : fluid kinematic viscosity
!
!              and a "&velbound" namelist with:
!              vbcint  : condición de borde en r = rint ('noslip')
!              vbcext  : condición de borde en r = rext ('noslip')
!
! DATE       : 11/30/25 (DLR)
! =====================================================================

module hd_mod
  use equationbase_mod
  use gstate_mod
  use boundary

  implicit none

  ! ================= Solver traits ===================================
  type, public  :: NHTraits
    real(kind=GP) :: nu = 0.0_GP  ! kinematic viscosity
  end type NHTraits

  ! ================= Solver ==========================================
  ! Define class:
  type, extends(VelocityBase) :: HDSolver
    ! Member data:
    logical           :: binit_  = .false. ! is initialized?
    type (NHTraits)   :: traits_
    type  (BCPLAN)    :: vplanbc_          ! velocity boundary plan
    complex(kind=GP), allocatable, dimension(:,:) :: pol_ ! W, en (lm,r)
  CONTAINS
    procedure, public :: init          =>          init_impl ! init method
    procedure, public :: dudt          =>          dudt_impl ! RHS method
    procedure, public :: end_stage     =>     end_stage_impl ! RK stage correction
    procedure, public :: global        =>        global_impl ! Writes global qtys
    procedure, public :: write_states  =>  write_states_impl ! Binary output
    procedure, public :: sync_device   =>   sync_device_impl ! pol_ to the device
    procedure, public :: sync_host     =>     sync_host_impl ! pol_ to the host
    procedure, public :: state_size    =>    state_size_impl ! state size
    procedure, public :: get_sstate    =>    get_sstate_impl ! get state name list
    procedure, public :: Solver_ctor   =>      HDSolver_ctor ! constructor
    final             :: HDSolver_dtor
  end type HDSolver

CONTAINS

  ! ===================================================================
  ! Solver initialization, this is where parameter files are read
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Subroutine to initialize the solver
  !! Reads the &HD and &velbound namelists, sets up the boundary
  !! conditions and W, and sets sector indices
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine init_impl(this)
    use commtypes
    use status
    use fft
    class  (HDSolver), intent (inout) :: this

    ! Temporary data to read from namelists:
    character(len=15)  :: vbcint,vbcext
    real  (kind=GP)    :: nu
    character(len=128) :: fidir,fodir,todir
    integer            :: ierr

    ! Required namelists:
    namelist / HD       / fidir,fodir,todir,nu
    namelist / velbound / vbcint,vbcext

    call MPI_COMM_SIZE(MPI_COMM_WORLD,this%nprocs_,ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD,this%myrank_,ierr)

    ! Get I/O and trait variables from input file:
    fidir = idir ! Set the default to status idir
    fodir = odir ! Set the default to status odir
    todir = '.'  ! Set the default to the current dir
    nu    = 0.0_GP
    if ( this%myrank_ .eq. 0 ) then
      open(1,file=this%infile_,status='unknown',form="formatted")
      read(1,NML=HD)
      close(1)
    endif
    call MPI_BCAST(fidir,128,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(fodir,128,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(todir,128,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(nu   ,1  ,GC_REAL      ,0,MPI_COMM_WORLD,ierr)
    this%traits_%nu = nu

    ! Boundary conditions for the velocity field, en rint y rext
    vbcint = ""; vbcext = ""
    if ( this%myrank_ .eq. 0 ) then
      open(1,file=this%infile_,status='unknown',form="formatted")
      read(1,NML=velbound)
      close(1)
    endif
    call MPI_BCAST(vbcint,15,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call MPI_BCAST(vbcext,15,MPI_CHARACTER,0,MPI_COMM_WORLD,ierr)
    call setup_bc(this%vplanbc_,planfc,(/ vbcint,vbcext /),'v')

    ! Potencial poloidal W, que llena end_stage
    call galloc(this%pol_, lmsta, lmend, nrc)
    this%pol_ = 0.0_GP

    ! Set I/O from inputfile data:
    this%idir_  = fidir ! If present in &HD, replaces the class default idir
    this%odir_  = fodir ! If present in &HD, replaces the class default odir
    this%todir_ = todir ! If present in &HD, replaces the class default todir

    this%nd_      = 3                        ! 3d
    this%nc_      = 2                        ! # state members (Z, phi)
    this%VELOCITY = 1                        ! start of vel sector

    allocate(this%sstate_(this%state_size()))
    call this%get_sstate(this%sstate_)
    this%binit_ = .true.
  end subroutine init_impl


  ! ===================================================================
  ! Computation of RHS, the solver equations are defined here
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Function to compute RHS. Por ahora solo la parte lineal,
  !! nu D_l Z y nu D_l phi, más el forzado; las condiciones de
  !! borde se imponen en end_stage
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine dudt_impl(this, time, uin, uf, dt, dudt)
    use grid, only: nrc
    use mpivars
    use gdevice, only: gdev_active
    implicit none

    class (HDSolver), intent(inout)             :: this
    real   (kind=GP), intent   (in)             :: time, dt
    type(GStateComp), intent(inout), target     :: uin(:),uf(:)
    type(GStateComp), intent(inout), target     :: dudt(:)
    complex(kind=GP), pointer, dimension(:,:)   :: tor,phi,ftor,fphi
    complex(kind=GP), pointer, dimension(:,:)   :: dtor,dphi
    complex(kind=GP), pointer, dimension(:,:)   :: C1,C2
    real   (kind=GP)                            :: nu
    integer                                     :: k,lm
    logical                                     :: bret

    if ( .not. this%binit_ ) then
      stop 'HDSolver::dudt: Solver not initialized'
    endif

    nu = this%traits_%nu

    tor  => uin (this%VELOCITY  )%ccomp
    phi  => uin (this%VELOCITY+1)%ccomp
    ftor => uf  (this%VELOCITY  )%ccomp
    fphi => uf  (this%VELOCITY+1)%ccomp
    dtor => dudt(this%VELOCITY  )%ccomp
    dphi => dudt(this%VELOCITY+1)%ccomp

    ! D_l de Z y de phi, en (lm,r). En temporarios, porque el
    ! stepper pasa el mismo arreglo como uin y como dudt
    call this%workspace_%get_complex_tmp(C1,bret)
    call this%workspace_%get_complex_tmp(C2,bret)
    call dlr(tor,C1)
    call dlr(phi,C2)

#if defined(GHOST_GPU)
!$omp target teams distribute parallel do collapse(2) if(target: gdev_active)
#else
!$omp parallel do private (lm)
#endif
    do k = 1,nrc
       do lm = lmsta,lmend
          dtor(lm,k) = nu*C1(lm,k)+ftor(lm,k)
          dphi(lm,k) = nu*C2(lm,k)+fphi(lm,k)
       end do
    end do

    call this%workspace_%free_complex_tmp(C1)
    call this%workspace_%free_complex_tmp(C2)
  end subroutine dudt_impl

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Al final de cada etapa: Z = 0 en las paredes, W a partir
  !! de phi con W = dW/dr = 0 (queda en pol_), y phi
  !! recalculado como D_l W solo en los puntos 1, 2, N-1
  !! y N, los únicos donde cambia
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine end_stage_impl(this, uout, o, norder)
    implicit none

    class (HDSolver), intent(inout)             :: this
    type(GStateComp), intent(inout), target     :: uout(:)
    integer         , intent   (in)             :: o, norder

    call v_imposebc_fast(uout(this%VELOCITY)%ccomp,uout(this%VELOCITY+1)%ccomp, &
             this%pol_)
  end subroutine end_stage_impl


  ! ===================================================================
  ! Computation of global quantities
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Function to compute and write global quantities. Por
  !! ahora no calcula nada: los diagnósticos en la cáscara
  !! quedan para después (DISENO.md, Postergado)
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine global_impl(this, uin, uf, t)
    class (HDSolver), intent(in)         :: this
    type(GStateComp), intent(in), target :: uin(:), uf(:)
    integer         , intent(in)         :: t
    return
  end subroutine global_impl


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Escribe la velocidad (u_r, u_theta, u_phi) en la grilla
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine write_states_impl(this, uin, planio)
    use iovar
    use status
    use filefmt
    implicit none

    class   (HDSolver), intent   (in)             :: this
    type  (GStateComp), intent(inout)             :: uin(:)
    type      (ioplan), intent   (in)             :: planio
    real     (kind=GP), pointer, dimension(:,:,:) :: R1,R2,R3
    logical                                       :: bret

    WRITE(ext, fmtext) tind
    call this%workspace_%get_real_tmp   (R1,bret)
    call this%workspace_%get_real_tmp   (R2,bret)
    call this%workspace_%get_real_tmp   (R3,bret)
    call torpol_to_vec(this%pol_,uin(this%VELOCITY)%ccomp,R1,R2,R3)
    call io_write(1,this%odir_,'vr',ext,planio,R1)
    call io_write(1,this%odir_,'vt',ext,planio,R2)
    call io_write(1,this%odir_,'vp',ext,planio,R3)
    call this%workspace_%free_real_tmp   (R1)
    call this%workspace_%free_real_tmp   (R2)
    call this%workspace_%free_real_tmp   (R3)
  end subroutine write_states_impl

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Copies W to the device
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine sync_device_impl(this)
    use gmem
    class (HDSolver), intent(inout) :: this
    call gupdate_to(this%pol_)
  end subroutine sync_device_impl


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Copies W to the host
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine sync_host_impl(this)
    use gmem
    class (HDSolver), intent(inout) :: this
    call gupdate_from(this%pol_)
  end subroutine sync_host_impl


  ! ===================================================================
  ! Solver specific methods
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Constructor
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine HDSolver_ctor(this, infile, workspace, plan)
    use iovar
    class  (HDSolver), intent(inout)         :: this
    type(GWorkspace) , intent(inout), target :: workspace
    type(ioplan)     , intent(inout), target :: plan
    character(len=*) , intent   (in)         :: infile
    this%infile_    =  infile    ! input file
    this%workspace_ => workspace
    this%planio_    => plan
    call this%init()
  end subroutine HDSolver_ctor


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Destructor
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine HDSolver_dtor(this)
    use gmem
    type  (HDSolver), intent(inout) :: this
    if (associated(this%workspace_)) nullify(this%workspace_)
    if (associated(this%planio_))    nullify(this%planio_)
    if (allocated(this%sstate_))     deallocate(this%sstate_)
    if (allocated(this%pol_))        call gfree(this%pol_)
  end subroutine HDSolver_dtor


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Get state variable names
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine get_sstate_impl(this, sstate)
    class  (HDSolver), intent   (in) :: this
    character (len=8), intent(inout) :: sstate(:)
    sstate(this%VELOCITY  ) = 'Z'
    sstate(this%VELOCITY+1) = 'phi'
  end subroutine get_sstate_impl


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Function to compute number of state members (equations)
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  PURE function state_size_impl(this) result(num)
    class(HDSolver), intent(in) :: this
    integer                     :: num
    num = this%nc_               ! # state members (Z, phi)
  end function state_size_impl

end module hd_mod
