!=================================================================
! PSEUDOSPECTRAL subroutines
!
! Rutinas pseudoespectrales de los escalares en la cáscara (por
! ahora, la temperatura de la ecuación del calor): el laplaciano
! escalar y la advección (advect3). Usan las rutinas comunes de
! pseudospec_hd.f90 (derivr, laplang, multr, dlr, saxpby_c), como
! pseudospec_scalar de GHOST. Los campos están en (lm,r), con forma
! (lmsta:lmend,nrc), salvo la velocidad de advect3, que está en la
! grilla, (nlat,nphi,ksta:kend). Hay que usar los módulos de
! sphp_mod.F90 y pseudospec_mod.f90 en cada programa que las llame.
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

!*****************************************************************
      SUBROUTINE advect3(a,b,c,d,e)
!-----------------------------------------------------------------
!
! Producto -u.grad(d) en el espacio físico, como advect3 de GHOST.
! Las componentes de la velocidad (u_r,u_theta,u_phi) están en la
! grilla (a, b y c) y el escalar d en (lm,r). La componente radial
! del gradiente sale de derivr y la síntesis escalar, y la angular
! de fftp2d_complex_to_grad_xy, que da r veces la parte angular de
! grad(d) y se divide por r en el producto. El producto vuelve a
! (lm,r) con fftp2d_real_to_complex_xy, sin filtro en r. Usa tres
! temporarios reales y uno complejo del pool, además del de derivr.
!
! Parameters
!     a: input matrix with u_r, in the physical space
!     b: input matrix with u_theta, in the physical space
!     c: input matrix with u_phi, in the physical space
!     d: input matrix with the scalar, in (lm,r)
!     e: at the output contains -u.grad(d), in (lm,r)
!-----------------------------------------------------------------

      USE fprecision
      USE commtypes
      USE mpivars
      USE grid
      USE fft
      USE class_GWorkspace3D, ONLY: gws
      IMPLICIT NONE

      REAL(KIND=GP), INTENT (IN), DIMENSION(nlat,nphi,ksta:kend) :: a,b,c
      COMPLEX(KIND=GP), INTENT (IN), DIMENSION(lmsta:lmend,nrc) :: d
      COMPLEX(KIND=GP), INTENT(OUT), DIMENSION(lmsta:lmend,nrc) :: e
      COMPLEX(KIND=GP), POINTER, DIMENSION(:,:) :: c1
      REAL(KIND=GP), POINTER, DIMENSION(:,:,:)  :: r1,r2,r3
      INTEGER :: i,j,k
      LOGICAL :: bret

      CALL gws%get_complex_tmp(c1,bret)
      CALL gws%get_real_tmp(r1,bret)
      CALL gws%get_real_tmp(r2,bret)
      CALL gws%get_real_tmp(r3,bret)
      CALL derivr(d,c1,1,'r')
      CALL fftp2d_complex_to_real_xy(planfc,c1,r1,MPI_COMM_WORLD)
      CALL fftp2d_complex_to_grad_xy(planfc,d,r2,r3,MPI_COMM_WORLD)
!$omp parallel do collapse(2) private (i)
      DO k = ksta,kend
         DO j = 1,nphi
            DO i = 1,nlat
               r1(i,j,k) = -(a(i,j,k)*r1(i,j,k)+(b(i,j,k)*r2(i,j,k) &
                            +c(i,j,k)*r3(i,j,k))/r(k))
            END DO
         END DO
      END DO
      CALL fftp2d_real_to_complex_xy(planfc,r1,e,MPI_COMM_WORLD)
      CALL gws%free_complex_tmp(c1)
      CALL gws%free_real_tmp(r1)
      CALL gws%free_real_tmp(r2)
      CALL gws%free_real_tmp(r3)

      RETURN
      END SUBROUTINE advect3
