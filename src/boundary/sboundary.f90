!======================================================================
! Condiciones de borde de un escalar (la temperatura) en las paredes
! de la cáscara. Tipos:
!   0 : valor fijo, T = valor dado, uniforme en la pared: solo el
!       modo l = 0 tiene valor, T_00 = sqrt(4 pi) valor (armónicos
!       ortonormales); los demás valen cero.
! Solo cambian los puntos de las paredes, k = 1 y k = nz-Cz.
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
! que usa s_imposebc. Por ahora el único tipo es el valor fijo, así que
! no hay nada más que preparar.
!  ARGUMENTS:
!    this   : 'this' instance of a BCPLAN. [INOUT]
!    planfc : FCPLAN that will be used for the boundary conditions. [INOUT]
!    bckind : tipo de condición en cada pared, rint y rext. [IN]
!    bcval  : valor del escalar en cada pared. [IN]
!---------------------------------------------------------------------------
      USE fcgram
 
      IMPLICIT NONE
 
      TYPE(BCPLAN), INTENT(INOUT)   :: this
      TYPE(FCPLAN), INTENT(INOUT)   :: planfc
      CHARACTER(len=15), INTENT(IN) :: bckind(2)
      REAL(KIND=GP), INTENT(IN)     :: bcval(2)

      this%bcint = s_parsebc(preprocess(bckind(1)))
      this%bcext = s_parsebc(preprocess(bckind(2)))
      this%valint = bcval(1)
      this%valext = bcval(2)

      RETURN
      END SUBROUTINE s_setup

!***************************************************************************
      SUBROUTINE s_imposebc(this,a)
!---------------------------------------------------------------------------
!  Impone las condiciones de borde del escalar 'a' en (lm,r): pone el
! valor de cada pared en k = 1 (rint) y en k = nz-Cz (rext). Una pared
! a temperatura uniforme solo le da valor al modo l = 0, que con los
! armónicos ortonormales de SHTns es sqrt(4 pi) por la temperatura;
! los demás modos valen cero en la pared. El resto de los puntos no
! se toca.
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
      INTEGER :: lm

!$omp parallel do
      DO lm = lmsta,lmend
         a(lm,1)     = 0.0_GP
         a(lm,nz-Cz) = 0.0_GP
         IF ( ell(lm) .eq. 0 ) THEN
            a(lm,1)     = SQRT(4*pi)*this%valint
            a(lm,nz-Cz) = SQRT(4*pi)*this%valext
         ENDIF
      END DO

      RETURN
      END SUBROUTINE s_imposebc
