!=================================================================
! PSEUDOSPECTRAL subroutines
!
! Rutinas pseudoespectrales de los escalares en la cáscara (por
! ahora, la temperatura de la ecuación del calor): el laplaciano
! escalar. Usan las rutinas comunes de pseudospec_hd.f90 (derivr,
! laplang, multr, dlr, saxpby_c), como pseudospec_scalar de GHOST.
! Los campos están en (lm,r), con forma (lmsta:lmend,nrc). Hay que
! usar los módulos de sphp_mod.F90 y pseudospec_mod.f90 en cada
! programa que las llame.
!=================================================================

!*****************************************************************
      SUBROUTINE laplr(a,b)
!-----------------------------------------------------------------
!
! Laplaciano de un escalar en la cáscara, de la matriz 'a' en (lm,r)
! (r es el radio): d^2a/dr^2 + (2/r) da/dr - l(l+1) a/r**2. Es D_l
! (dlr) más el término de la derivada primera, (2/r) da/dr, con
! derivr y multr, sumado con saxpby_c. Solo vale en (lm,r). Usa dos
! temporarios complejos del pool, además de los de dlr y derivr.
!
! Parameters
!     a  : input matrix in (lm,r)
!     b  : at the output contains the Laplacian of a, in (lm,r)
!-----------------------------------------------------------------

      USE fprecision
      USE mpivars
      USE grid
      USE class_GWorkspace3D, ONLY: gws
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT (IN), DIMENSION(lmsta:lmend,nrc) :: a
      COMPLEX(KIND=GP), INTENT(OUT), DIMENSION(lmsta:lmend,nrc) :: b
      COMPLEX(KIND=GP), POINTER, DIMENSION(:,:) :: c1,c2
      LOGICAL :: bret

      CALL dlr(a,b)
      CALL gws%get_complex_tmp(c1,bret)
      CALL gws%get_complex_tmp(c2,bret)
      CALL derivr(a,c1,1,'r')
      CALL multr(c1,c2,-1)
      CALL saxpby_c(b,b,1.0_GP,c2,2.0_GP)
      CALL gws%free_complex_tmp(c1)
      CALL gws%free_complex_tmp(c2)

      RETURN
      END SUBROUTINE laplr
