! ===================================================================
! NAME       : equation_base.f90
! DESCRIPTION: Forms base class for all PDEs
!
! SPECTER version of GHOST's equation_base.f90 (new_paradigm branch),
! with end_stage and sync_host. REDONDITO: write_states writes the
! state members in spectral space, as they are.
!
! DATE       : 11/29/25 (DLR)
! ===================================================================

module equationbase_mod
  use class_GWorkspace3D
  use gstate_mod
  use iovar
  implicit none

  private :: Solver_ctor_interface, init_interface
  private :: dudt_interface       , global_interface
  private :: state_size_interface

  ! ================= Base class for all PDEs =======================
  ! Define an abstract base class
  type, abstract :: EquationBase
      type(GWorkspace), pointer     :: workspace_ => null()
      type    (ioplan), pointer     :: planio_    => null()
      integer                       :: myrank_     ! MPI rank
      integer                       :: nprocs_     ! MPI rank
      character(len=8), allocatable :: sstate_(:)  ! state member nanes
      character(len=128)            :: infile_     ! config file name
      character(len=128)            :: odir_,idir_ ! internal class I/O directories
      character(len=128)            :: todir_      ! internal class TXT output dir
    contains
      procedure(Solver_ctor_interface), deferred :: Solver_ctor ! Constructor
      procedure(init_interface),        deferred :: init        ! init method
      procedure(dudt_interface),        deferred :: dudt        ! RHS method
      procedure(global_interface),      deferred :: global      ! Global qtys
      procedure(state_size_interface),  deferred :: state_size  ! Number of states
      procedure, public                          :: end_stage   ! After each RK stage
      procedure, public                          :: write_states
      procedure, public                          :: sync_device ! Aux. arrays to the device
      procedure, public                          :: sync_host   ! Aux. arrays to the host
  end type EquationBase

  type, abstract, extends(EquationBase) :: VelocityBase
      integer :: VELOCITY    ! start of velocity sector
      integer :: nd_         ! problem dimension
      integer :: nc_         ! # vector field components
  end type VelocityBase

  abstract interface
     subroutine Solver_ctor_interface(this, infile, workspace, plan)
       use class_GWorkspace3D
       use iovar
       import :: EquationBase
       class(EquationBase), intent(inout)         :: this
       type(GWorkspace)   , intent(inout), target :: workspace
       type(ioplan)       , intent(inout), target :: plan
       character(len=*)   , intent   (in)         :: infile
     end subroutine Solver_ctor_interface

     subroutine init_interface(this)
       import :: EquationBase
       class (EquationBase), intent (inout) :: this
     end subroutine init_interface

     subroutine dudt_interface(this, time, uin, uf, dt, dudt)
       use gstate_mod
       import :: EquationBase
       class(EquationBase), intent(inout)         :: this
       real      (kind=GP), intent   (in)         :: time, dt
       type   (GStateComp), intent(inout), target :: uin(:),uf(:)
       type   (GStateComp), intent(inout), target :: dudt(:)
     end subroutine dudt_interface

     subroutine global_interface(this, uin, uf, t)
       use gstate_mod
       use fprecision
       use status
       import :: EquationBase
       class(EquationBase), intent(in)            :: this
       type   (GStateComp), intent(in), target    :: uin(:),uf(:)
       integer            , intent(in)            :: t
     end subroutine global_interface

     function state_size_interface(this) result(num)
       import :: EquationBase
       class(EquationBase), intent   (in)         :: this
       integer                                    :: num
     end function state_size_interface
  end interface

CONTAINS

  ! ===================================================================
  ! Concrete methods inherited by all solvers
  ! ===================================================================

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Correction after each RK stage (boundary conditions and
  !! projection in solvers with walls). Default: no correction.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine end_stage(this, uout, o, norder)
    class (EquationBase), intent(inout)         :: this
    type    (GStateComp), intent(inout), target :: uout(:)
    integer             , intent   (in)         :: o, norder
    return
  end subroutine end_stage


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Copies the auxiliary arrays of the solver (if any) to the
  !! device, after they are set by the initial conditions and the
  !! forcing. Default: the solver has no auxiliary arrays.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine sync_device(this)
    class (EquationBase), intent(inout) :: this
    return
  end subroutine sync_device


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Copies the auxiliary arrays of the solver (if any) to the
  !! host, before the output. Default: the solver has no
  !! auxiliary arrays.
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  subroutine sync_host(this)
    class (EquationBase), intent(inout) :: this
    return
  end subroutine sync_host

  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !! Concrete method to write field states
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  subroutine write_states(this, uin, planio)
    use iovar
    use status
    use filefmt
    use fft
    use commtypes
    implicit none

    class (EquationBase), intent   (in)             :: this
    type    (GStateComp), intent(inout)             :: uin(:)
    type        (ioplan), intent   (in)             :: planio
    real       (kind=GP), pointer, dimension(:,:,:) :: R1
    integer                          :: state_size,nc
    logical                          :: bret

    WRITE(ext, fmtext) tind
    call this%workspace_%get_real_tmp   (R1,bret)
    state_size = this%state_size()
    do nc = 1,state_size
      call fftp2d_complex_to_real_xy(planfc,uin(nc)%ccomp,R1,MPI_COMM_WORLD)
      call io_write(1,this%odir_,trim(this%sstate_(nc)),ext,planio,R1)
    end do
    call this%workspace_%free_real_tmp   (R1)

  end subroutine write_states

end module equationbase_mod
