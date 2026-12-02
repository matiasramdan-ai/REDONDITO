!======================================================================
! Condiciones de borde de un escalar (la temperatura) en las paredes
! de la cáscara. Tipos:
!   0 : valor fijo, T = valor dado, uniforme en la pared: solo el
!       modo l = 0 tiene valor, T_00 = sqrt(4 pi) valor (armónicos
!       ortonormales); los demás valen cero.
!   1 : flujo nulo, dT/dr = 0.
! Solo cambian los puntos de las paredes, k = 1 y k = nz-Cz: las dos
! condiciones forman un sistema de 2x2 para esos dos valores, con
! las filas 1 y nz-Cz de la matriz de d/dr de FC-Gram si hay flujo
! nulo (esa derivada usa todos los puntos, así que las dos paredes
! quedan acopladas).
!======================================================================

!***********************************************************************
      FUNCTION s_parsebc(str) RESULT(bc)
!-----------------------------------------------------------------------
!  Function to map a given string value denoting a BC type into an 
!  integer for internal module usage.
!-----------------------------------------------------------------------
      USE mpivars
      USE commtypes
      IMPLICIT NONE

      CHARACTER(len=*), INTENT(IN) :: str
      INTEGER                      :: bc

      IF ( str .eq. 'fixed' ) THEN
         bc = 0
      ELSE IF ( str .eq. 'flux' ) THEN
         bc = 1
      ELSE
         IF ( myrank .eq. 0 ) PRINT*, "[ERROR] Unknown boundary ",& 
             "condition type", str, " Aborting..."
         CALL MPI_FINALIZE(ierr)
         STOP
      ENDIF
      RETURN
      ENDFUNCTION s_parsebc

!***************************************************************************
      SUBROUTINE s_setup(this,planfc,bckind,bcval)
!---------------------------------------------------------------------------
!  Guarda en el plan el tipo y el valor de la condición de cada pared,
! las filas 1 y nz-Cz de la matriz de d/dr (d1bor) y la inversa de la
! matriz de 2x2 de las dos condiciones sobre los valores en las paredes
! (sbinv), que usa s_imposebc.
!  ARGUMENTS:
!    this   : 'this' instance of a BCPLAN. [INOUT]
!    planfc : FCPLAN that will be used for the boundary conditions. [INOUT]
!    bckind : tipo de condición en cada pared, rint y rext. [IN]
!    bcval  : valor del escalar en cada pared (tipo 0). [IN]
!---------------------------------------------------------------------------
      USE fcgram
      USE grid, ONLY: nz,Cz 
      IMPLICIT NONE
 
      TYPE(BCPLAN), INTENT(INOUT)   :: this
      TYPE(FCPLAN), INTENT(INOUT)   :: planfc
      CHARACTER(len=15), INTENT(IN) :: bckind(2)
      REAL(KIND=GP), INTENT(IN)     :: bcval(2)
      REAL(KIND=GP), ALLOCATABLE    :: d1(:,:)
      REAL(KIND=GP)                 :: a(2,2),det
      INTEGER                       :: n

      n = nz-Cz
      this%bcint  = s_parsebc(preprocess(bckind(1)))
      this%bcext  = s_parsebc(preprocess(bckind(2)))
      this%valint = bcval(1)
      this%valext = bcval(2)

      ! Las filas 1 y n de la matriz de d/dr
      ALLOCATE( d1(n,n) )
      CALL derivr_mat(1,d1)
      IF ( ALLOCATED(d1bor) ) DEALLOCATE( d1bor )
      ALLOCATE( d1bor(2,n) )
      d1bor(1,:) = d1(1,:)
      d1bor(2,:) = d1(n,:)
      DEALLOCATE( d1 )

      ! Matriz de las condiciones sobre (T(1),T(n)), y su inversa
      a = 0.0_GP
      a(1,1) = 1.0_GP
      a(2,2) = 1.0_GP
      IF ( this%bcint .eq. 1 ) a(1,:) = (/ d1bor(1,1),d1bor(1,n) /)
      IF ( this%bcext .eq. 1 ) a(2,:) = (/ d1bor(2,1),d1bor(2,n) /)
      det = a(1,1)*a(2,2)-a(1,2)*a(2,1)
      this%sbinv(1,1) =  a(2,2)/det
      this%sbinv(1,2) = -a(1,2)/det
      this%sbinv(2,1) = -a(2,1)/det
      this%sbinv(2,2) =  a(1,1)/det

      RETURN
      END SUBROUTINE s_setup

!***************************************************************************
      SUBROUTINE s_imposebc(this,a)
!---------------------------------------------------------------------------
!  Impone las condiciones de borde del escalar 'a' en (lm,r): cambia
! solo los valores en las dos paredes. El lado derecho de cada
! condición es el valor de la pared (tipo 0; solo en l = 0) o menos la
! derivada sin los dos puntos de las paredes (tipo 1).
!  ARGUMENTS:
!    this : 'this' instance of a BCPLAN. [IN]
!    a    : escalar en (lm,r). [INOUT]
!---------------------------------------------------------------------------
      USE grid, ONLY: nz,Cz
      USE mpivars
      USE kes
      USE var
      IMPLICIT NONE

      TYPE(BCPLAN), INTENT(IN) :: this
      COMPLEX(KIND=GP), INTENT(INOUT), DIMENSION(lmsta:lmend,nz) :: a
      COMPLEX(KIND=GP) :: b(2)
      INTEGER          :: lm,n


      n = nz-Cz
!$omp parallel do private (b)
      DO lm = lmsta,lmend
         IF ( this%bcint .eq. 0 ) THEN
            b(1) = 0.0_GP
            IF ( ell(lm) .eq. 0 ) b(1) = SQRT(4*pi)*this%valint
         ELSE
            b(1) = -SUM(d1bor(1,2:n-1)*a(lm,2:n-1))
         ENDIF
         IF ( this%bcext .eq. 0 ) THEN
            b(2) = 0.0_GP
            IF ( ell(lm) .eq. 0 ) b(2) = SQRT(4*pi)*this%valext
         ELSE
            b(2) = -SUM(d1bor(2,2:n-1)*a(lm,2:n-1))
         ENDIF
         a(lm,1) = this%sbinv(1,1)*b(1)+this%sbinv(1,2)*b(2)
         a(lm,n) = this%sbinv(2,1)*b(1)+this%sbinv(2,2)*b(2)
      END DO

      RETURN
      END SUBROUTINE s_imposebc
