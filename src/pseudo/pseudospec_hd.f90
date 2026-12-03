!=================================================================
! PSEUDOSPECTRAL subroutines
!
! Rutinas pseudoespectrales de la cáscara: derivadas radiales con
! FC-Gram, el laplaciano angular, potencias de r, el operador D_l,
! el producto vectorial en el espacio físico, combinaciones
! lineales, el filtro radial y copias. Los campos están en (lm,r) o
! en (lm,kr), con forma (lmsta:lmend,nrc), o en el espacio físico,
! con forma (nlat,nphi,ksta:kend). Hay que usar los módulos de
! sphp_mod.F90 y pseudospec_mod.f90 en cada programa que las llame.
!
! Adaptado de pseudospec_hd de SPECTER, 2019 Mauro Fontana & Pablo
! D. Mininni. Department of Physics, Facultad de Ciencias Exactas y
! Naturales, Universidad de Buenos Aires.
!=================================================================

!*****************************************************************
      SUBROUTINE derivr(a,b,p,esp)
!-----------------------------------------------------------------
!
! Derivada radial de orden p de la matriz 'a' (r es el radio), en
! el espacio que indica esp: llama a derivr_r en (lm,r) o a
! derivr_k en (lm,kr). Las derivadas angulares salen de SHTns, en
! la síntesis.
!
! Parameters
!     a   : input matrix
!     b   : at the output contains the derivative d^p a/dz^p, en el
!           mismo espacio que a
!     p   : orden de la derivada
!     esp : espacio de a y b, 'r' para (lm,r) o 'k' para (lm,kr)
!
      USE fprecision
      USE commtypes
      USE grid
      USE mpivars
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT (IN), DIMENSION(lmsta:lmend,nrc) :: a
      COMPLEX(KIND=GP), INTENT(OUT), DIMENSION(lmsta:lmend,nrc) :: b
      INTEGER, INTENT(IN)          :: p
      CHARACTER(len=1), INTENT(IN) :: esp

      SELECT CASE (esp)
      CASE ('r')
         CALL derivr_r(a,b,p)
      CASE ('k')
         CALL derivr_k(a,b,p)
      CASE DEFAULT
         IF ( myrank .eq. 0 ) PRINT*, "[ERROR] Unknown space ", &
             esp, " in derivr. Aborting..."
         CALL MPI_FINALIZE(ierr)
         STOP
      END SELECT

      RETURN
      END SUBROUTINE derivr

!*****************************************************************
      SUBROUTINE derivr_k(a,b,p)
!-----------------------------------------------------------------
!
! Derivada radial de orden p de la matriz 'a' en (lm,kr):
! multiplica por (i kr)**p (r es el radio).
!
! Parameters
!     a  : input matrix in (lm,kr)
!     b  : at the output contains d^p a/dz^p, in (lm,kr)
!     p  : orden de la derivada
!
      USE kes
      USE var
      USE grid
      USE mpivars
      USE gdevice, ONLY: gdev_active
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT (IN), DIMENSION(lmsta:lmend,nrc) :: a
      COMPLEX(KIND=GP), INTENT(OUT), DIMENSION(lmsta:lmend,nrc) :: b
      INTEGER, INTENT(IN) :: p
      COMPLEX(KIND=GP) :: ip
      INTEGER :: lm,k

! i**p se calcula una vez, fuera del lazo
      ip = im**p
#if defined(GHOST_GPU)
!$omp target teams distribute parallel do collapse(2) if(target: gdev_active)
#else
!$omp parallel do private (lm)
#endif
      DO k = 1,nrc
         DO lm = lmsta,lmend
            b(lm,k) = ip*kr(k)**p*a(lm,k)
         END DO
      END DO

      RETURN
      END SUBROUTINE derivr_k

!*****************************************************************
      SUBROUTINE derivr_r(a,b,p)
!-----------------------------------------------------------------
!
! Derivada radial de orden p de la matriz 'a' en (lm,r): ida a
! (lm,kr) con FC-Gram, derivr_k y vuelta. La ida se hace sobre una
! copia, así la entrada no cambia.
!
! Parameters
!     a  : input matrix in (lm,r)
!     b  : at the output contains d^p a/dz^p, in (lm,r)
!     p  : orden de la derivada
!
      USE fprecision
      USE commtypes
      USE mpivars
      USE grid
      USE fft
      USE class_GWorkspace3D, ONLY: gws
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT (IN), DIMENSION(lmsta:lmend,nrc) :: a
      COMPLEX(KIND=GP), INTENT(OUT), DIMENSION(lmsta:lmend,nrc) :: b
      COMPLEX(KIND=GP), POINTER, DIMENSION(:,:) :: c1
      INTEGER, INTENT(IN) :: p
      LOGICAL :: bret

      CALL gws%get_complex_tmp(c1,bret)
      CALL copy(a,c1)
      CALL fftp1d_real_to_complex_z(planfc,c1,MPI_COMM_WORLD)
      CALL derivr_k(c1,b,p)
      CALL fftp1d_complex_to_real_z(planfc,b,MPI_COMM_WORLD)
      CALL gws%free_complex_tmp(c1)

      RETURN
      END SUBROUTINE derivr_r

!*****************************************************************
      SUBROUTINE laplang(a,b)
!-----------------------------------------------------------------
!
! Laplaciano angular de la matriz 'a': el laplaciano sobre la
! esfera de radio uno, que multiplica cada modo por -l(l+1). Vale
! en (lm,r) y en (lm,kr), porque no depende de r. El laplaciano
! horizontal es este dividido por r**2.
!
! Parameters
!     a: input matrix
!     b: at the output contains the angular Laplacian
!
      USE kes
      USE grid
      USE mpivars
      USE gdevice, ONLY: gdev_active
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT (IN), DIMENSION(lmsta:lmend,nrc) :: a
      COMPLEX(KIND=GP), INTENT(OUT), DIMENSION(lmsta:lmend,nrc) :: b
      INTEGER :: lm,k

#if defined(GHOST_GPU)
!$omp target teams distribute parallel do collapse(2) if(target: gdev_active)
#else
!$omp parallel do private (lm)
#endif
      DO k = 1,nrc
         DO lm = lmsta,lmend
            b(lm,k) = -ell(lm)*(ell(lm)+1)*a(lm,k)
         END DO
      END DO

      RETURN
      END SUBROUTINE laplang

!*****************************************************************
      SUBROUTINE multr(a,b,p)
!-----------------------------------------------------------------
!
! Multiplica la matriz 'a' en (lm,r) por r**p, con p entero
! (r es el radio).
!
! Parameters
!     a  : input matrix
!     b  : at the output contains r**p a
!     p  : potencia de r
!
      USE grid
      USE mpivars
      USE gdevice, ONLY: gdev_active
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT (IN), DIMENSION(lmsta:lmend,nrc) :: a
      COMPLEX(KIND=GP), INTENT(OUT), DIMENSION(lmsta:lmend,nrc) :: b
      INTEGER, INTENT(IN) :: p
      INTEGER :: lm,k

#if defined(GHOST_GPU)
!$omp target teams distribute parallel do collapse(2) if(target: gdev_active)
#else
!$omp parallel do private (lm)
#endif
      DO k = 1,nrc
         DO lm = lmsta,lmend
            b(lm,k) = r(k)**p*a(lm,k)
         END DO
      END DO

      RETURN
      END SUBROUTINE multr

!*****************************************************************
      SUBROUTINE prodvec(ar,at,ap,br,bt,bp,cr,ct,cp)
!-----------------------------------------------------------------
!
! Producto vectorial C = A x B punto a punto en el espacio físico
! (theta,phi,r), con las componentes en (r,theta,phi), en el orden
! en que salen de fftp2d_qst_to_vec. No hace falta normalizar: las
! transformadas de sphp ya salen normalizadas.
!
! Parameters
!     ar,at,ap : componentes r, theta y phi de A
!     br,bt,bp : componentes r, theta y phi de B
!     cr,ct,cp : componentes r, theta y phi de A x B [output]
!
      USE fprecision
      USE mpivars
      USE grid, ONLY: nlat,nphi
      USE gdevice, ONLY: gdev_active
      IMPLICIT NONE

      REAL(KIND=GP), INTENT (IN), DIMENSION(nlat,nphi,ksta:kend) :: ar,at,ap
      REAL(KIND=GP), INTENT (IN), DIMENSION(nlat,nphi,ksta:kend) :: br,bt,bp
      REAL(KIND=GP), INTENT(OUT), DIMENSION(nlat,nphi,ksta:kend) :: cr,ct,cp
      INTEGER :: i,j,k

#if defined(GHOST_GPU)
!$omp target teams distribute parallel do collapse(3) if(target: gdev_active)
#else
!$omp parallel do collapse(2) private (i)
#endif
      DO k = ksta,pkend
         DO j = 1,nphi
            DO i = 1,nlat
               cr(i,j,k) = at(i,j,k)*bp(i,j,k)-ap(i,j,k)*bt(i,j,k)
               ct(i,j,k) = ap(i,j,k)*br(i,j,k)-ar(i,j,k)*bp(i,j,k)
               cp(i,j,k) = ar(i,j,k)*bt(i,j,k)-at(i,j,k)*br(i,j,k)
            END DO
         END DO
      END DO

      RETURN
      END SUBROUTINE prodvec

!*****************************************************************
      SUBROUTINE dlr(a,b)
!-----------------------------------------------------------------
!
! Operador D_l = d^2/dr^2 - l(l+1)/r**2 de la matriz 'a' en (lm,r)
! (r es el radio): la parte radial con derivr y la angular con
! laplang y multr, sumadas con saxpby_c. Solo vale en (lm,r),
! porque 1/r**2 no es diagonal en kr. Usa dos temporarios
! complejos del pool (derivr usa uno, antes de pedir estos).
!
! Parameters
!     a  : input matrix in (lm,r)
!     b  : at the output contains D_l a, in (lm,r)
!
      USE fprecision
      USE mpivars
      USE grid
      USE class_GWorkspace3D, ONLY: gws
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT (IN), DIMENSION(lmsta:lmend,nrc) :: a
      COMPLEX(KIND=GP), INTENT(OUT), DIMENSION(lmsta:lmend,nrc) :: b
      COMPLEX(KIND=GP), POINTER, DIMENSION(:,:) :: c1,c2
      LOGICAL :: bret

      CALL derivr(a,b,2,'r')
      CALL gws%get_complex_tmp(c1,bret)
      CALL gws%get_complex_tmp(c2,bret)
      CALL laplang(a,c1)
      CALL multr(c1,c2,-2)
      CALL saxpby_c(b,b,1.0_GP,c2,1.0_GP)
      CALL gws%free_complex_tmp(c1)
      CALL gws%free_complex_tmp(c2)

      RETURN
      END SUBROUTINE dlr

!*****************************************************************
      SUBROUTINE saxpby_c(z,x,a,y,b)
!-----------------------------------------------------------------
!
! Computes z = ax + by for complex x, y. Vale en (lm,r) y en
! (lm,kr). z puede ser el mismo arreglo que x o que y, porque la
! cuenta es punto a punto.
!
! Parameters
!     z     : output
!     x,y   : input arrays
!     a, b  : constants
!
      USE fprecision
      USE grid, ONLY: nrc
      USE mpivars
      USE gdevice, ONLY: gdev_active
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT(INOUT), DIMENSION(lmsta:lmend,nrc) :: z
      COMPLEX(KIND=GP), INTENT   (IN), DIMENSION(lmsta:lmend,nrc) :: x,y
      REAL   (KIND=GP), INTENT   (IN)                            :: a,b
      INTEGER                                                    :: lm,k

#if defined(GHOST_GPU)
!$omp target teams distribute parallel do collapse(2) if(target: gdev_active)
#else
!$omp parallel do private (lm)
#endif
      DO k = 1,nrc
         DO lm = lmsta,lmend
            z(lm,k) = a*x(lm,k) + b*y(lm,k)
         END DO
      END DO

      RETURN
      END SUBROUTINE saxpby_c

!*****************************************************************
      SUBROUTINE saxpby_r(z,x,a,y,b)
!-----------------------------------------------------------------
!
! Computes z = ax + by for real x, y, en el espacio físico
! (theta,phi,r). z puede ser el mismo arreglo que x o que y,
! porque la cuenta es punto a punto.
!
! Parameters
!     z     : output
!     x,y   : input arrays
!     a, b  : constants
!
      USE fprecision
      USE grid, ONLY: nlat,nphi
      USE mpivars
      USE gdevice, ONLY: gdev_active
      IMPLICIT NONE

      REAL(KIND=GP), INTENT(INOUT), DIMENSION(nlat,nphi,ksta:kend) :: z
      REAL(KIND=GP), INTENT   (IN), DIMENSION(nlat,nphi,ksta:kend) :: x,y
      REAL(KIND=GP), INTENT   (IN)                                 :: a,b
      INTEGER                                                      :: i,j,k

#if defined(GHOST_GPU)
!$omp target teams distribute parallel do collapse(3) if(target: gdev_active)
#else
!$omp parallel do collapse(2) private (i)
#endif
      DO k = ksta,kend
         DO j = 1,nphi
            DO i = 1,nlat
               z(i,j,k) = a*x(i,j,k) + b*y(i,j,k)
            END DO
         END DO
      END DO

      RETURN
      END SUBROUTINE saxpby_r

!*****************************************************************
      SUBROUTINE fc_filter(a,esp)
!-----------------------------------------------------------------
!
! Filters a field along r (the radius) using exponential tails,
! with the formula a*exp(-alpha(2 kr/ N)**2p), en el espacio que
! indica esp: llama a fc_filter_r en (lm,r) o a fc_filter_k en
! (lm,kr). En los ángulos no hace falta: el no lineal se trunca en
! lmax, con la regla de 3/2 de la grilla.
!
! Parameters
!     a    : input/output array
!     esp  : espacio de a, 'r' para (lm,r) o 'k' para (lm,kr)
!
      USE fprecision
      USE commtypes
      USE grid
      USE mpivars
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT(INOUT), DIMENSION(lmsta:lmend,nrc) :: a
      CHARACTER(len=1), INTENT(IN) :: esp

      SELECT CASE (esp)
      CASE ('r')
         CALL fc_filter_r(a)
      CASE ('k')
         CALL fc_filter_k(a)
      CASE DEFAULT
         IF ( myrank .eq. 0 ) PRINT*, "[ERROR] Unknown space ", &
             esp, " in fc_filter. Aborting..."
         CALL MPI_FINALIZE(ierr)
         STOP
      END SELECT

      RETURN
      END SUBROUTINE fc_filter

!*****************************************************************
      SUBROUTINE fc_filter_k(a)
!-----------------------------------------------------------------
!
! Filters a field in (lm,kr) along r (the radius) using exponential
! tails, with the formula a*exp(-alpha(2 kr/ N)**2p).
!
! Parameters
!     a    : input/output array

      USE fprecision
      USE kes
      USE mpivars
      USE grid
      USE boxsize
      USE gdevice, ONLY: gdev_active
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT(INOUT), DIMENSION(lmsta:lmend,nrc) :: a
      DOUBLE PRECISION, PARAMETER  :: alpha=16*log(10d0), p=50d0
      INTEGER :: lm,k

#if defined(GHOST_GPU)
!$omp target teams distribute parallel do collapse(2) if(target: gdev_active)
#else
!$omp parallel do private (lm)
#endif
      DO k = 1,nrc
         DO lm = lmsta,lmend
            a(lm,k) = a(lm,k)*exp(-alpha*(2*kr(k)/nrc/Dkr)**(2*p))
         END DO
      END DO

      RETURN
      END SUBROUTINE fc_filter_k

!*****************************************************************
      SUBROUTINE fc_filter_r(a)
!-----------------------------------------------------------------
!
! Filters a field in (lm,r) along r (the radius): ida a (lm,kr)
! con FC-Gram, fc_filter_k y vuelta, en el mismo arreglo (el
! filtro se aplica en el lugar, así que no hace falta copia).
!
! Parameters
!     a    : input/output array in (lm,r)

      USE fprecision
      USE commtypes
      USE mpivars
      USE grid
      USE fft
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT(INOUT), DIMENSION(lmsta:lmend,nrc) :: a

      CALL fftp1d_real_to_complex_z(planfc,a,MPI_COMM_WORLD)
      CALL fc_filter_k(a)
      CALL fftp1d_complex_to_real_z(planfc,a,MPI_COMM_WORLD)

      RETURN
      END SUBROUTINE fc_filter_r

!*****************************************************************
      SUBROUTINE copy(a,b)
!-----------------------------------------------------------------
!
! Copies the complex matrix 'a' into 'b', b = a. Vale en (lm,r) y
! en (lm,kr).
!
      USE fprecision
      USE grid
      USE mpivars
      USE gdevice, ONLY: gdev_active
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT (IN), DIMENSION(lmsta:lmend,nrc) :: a
      COMPLEX(KIND=GP), INTENT(OUT), DIMENSION(lmsta:lmend,nrc) :: b
      INTEGER :: lm,k

#if defined(GHOST_GPU)
!$omp target teams distribute parallel do collapse(2) if(target: gdev_active)
#else
!$omp parallel do private (lm)
#endif
      DO k = 1,nrc
         DO lm = lmsta,lmend
            b(lm,k) = a(lm,k)
         END DO
      END DO
      RETURN
      END SUBROUTINE copy

!*****************************************************************
      SUBROUTINE energy(pol,tor,d)
!-----------------------------------------------------------------
!
! Energía media del campo u = curl curl (W e_r) + curl (Z e_r) en la
! cáscara, <|u|^2> (sin el 1/2, como SPECTER):
!   d = 1/V int sum_lm C_m l(l+1) [l(l+1)|W|^2/r^2 + |dW/dr|^2
!       + |Z|^2] dr ,
! con C_m = 1 si m = 0 y 2 si m > 0 (armónicos ortonormales de
! SHTns, que guarda solo m >= 0), V = 4 pi (rext^3-rint^3)/3 y la
! integral en r con la regla del trapecio (rwgt). Usa un temporario
! complejo del pool. The output is only valid in the first node.
!
! Parameters
!     pol: input matrix with W, in (lm,r)
!     tor: input matrix with Z, in (lm,r)
!     d  : at the output contains the energy
!-----------------------------------------------------------------

      USE fprecision
      USE commtypes
      USE mpivars
      USE grid
      USE kes
      USE var
      USE class_GWorkspace3D, ONLY: gws
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT(IN), DIMENSION(lmsta:lmend,nrc) :: pol,tor
      DOUBLE PRECISION, INTENT(OUT) :: d
      COMPLEX(KIND=GP), POINTER, DIMENSION(:,:) :: c1
      DOUBLE PRECISION  :: dloc
      REAL(KIND=GP)     :: tmp,cm,ll
      INTEGER           :: k,lm
      LOGICAL           :: bret

      CALL gws%get_complex_tmp(c1,bret)
      CALL derivr(pol,c1,1,'r')
      ! (rext-rint)/V, para pasar de los pesos del promedio en r a
      ! la integral dividida por el volumen
      tmp = 3*(r(nr)-r(1))/(4*pi*(r(nr)**3-r(1)**3))
      dloc = 0.0D0
!$omp parallel do private (lm,cm,ll) reduction(+:dloc)
      DO k = 1,nr
         DO lm = lmsta,lmend
            cm = 2.0_GP
            IF (emm(lm).eq.0) cm = 1.0_GP
            ll = REAL(ell(lm)*(ell(lm)+1),KIND=GP)
            dloc = dloc+cm*ll*(ll*(REAL(pol(lm,k))**2+          &
                   AIMAG(pol(lm,k))**2)/r(k)**2+REAL(c1(lm,k))**2+ &
                   AIMAG(c1(lm,k))**2+REAL(tor(lm,k))**2+         &
                   AIMAG(tor(lm,k))**2)*rwgt(k)*tmp
         END DO
      END DO
      CALL gws%free_complex_tmp(c1)
      CALL MPI_REDUCE(dloc,d,1,MPI_DOUBLE_PRECISION,MPI_SUM,0, &
                      MPI_COMM_WORLD,ierr)

      RETURN
      END SUBROUTINE energy

!*****************************************************************
      SUBROUTINE normvec(pol,tor,d)
!-----------------------------------------------------------------
!
! Normaliza el campo u = curl curl (W e_r) + curl (Z e_r):
! multiplica W y Z por el mismo factor para que <|u|^2> (energy)
! valga d.
!
! Parameters
!     pol: input/output matrix with W, in (lm,r)
!     tor: input/output matrix with Z, in (lm,r)
!     d  : input specifying the desired value of <|u|^2>
!-----------------------------------------------------------------

      USE fprecision
      USE commtypes
      USE mpivars
      USE grid
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT(INOUT), DIMENSION(lmsta:lmend,nrc) :: pol,tor
      REAL(KIND=GP), INTENT(IN) :: d
      DOUBLE PRECISION  :: tmp
      REAL(KIND=GP)     :: rmp
      INTEGER :: k,lm

      CALL energy(pol,tor,tmp)
      CALL MPI_BCAST(tmp,1,MPI_DOUBLE_PRECISION,0,MPI_COMM_WORLD,ierr)
      rmp = sqrt(d/tmp)

!$omp parallel do private (lm)
      DO k = 1,nrc
         DO lm = lmsta,lmend
            pol(lm,k) = pol(lm,k)*rmp
            tor(lm,k) = tor(lm,k)*rmp
         END DO
      END DO

      RETURN
      END SUBROUTINE normvec

!*****************************************************************
      SUBROUTINE torpol_to_vec(pol,tor,vr,vt,vp)
!-----------------------------------------------------------------
!
! Velocidad u = curl curl (W e_r) + curl (Z e_r) en el espacio
! físico a partir de W y Z en (lm,r): arma los coeficientes de SHTns
! Q = l(l+1) W/r**2, S = (dW/dr)/r y T = Z/r y los sintetiza con
! fftp2d_qst_to_vec, como torpol_to_spat de MagIC. La entrada no se
! modifica. Usa cuatro temporarios complejos del pool (uno lo usa
! derivr).
!
! Parameters
!     pol     : input matrix with W, in (lm,r)
!     tor     : input matrix with Z, in (lm,r)
!     vr,vt,vp: at the output contain u_r, u_theta and u_phi, in the
!               physical space
!-----------------------------------------------------------------

      USE fprecision
      USE commtypes
      USE mpivars
      USE grid
      USE kes
      USE fft
      USE class_GWorkspace3D, ONLY: gws
      IMPLICIT NONE

      COMPLEX(KIND=GP), INTENT(IN), DIMENSION(lmsta:lmend,nrc)    :: pol,tor
      REAL(KIND=GP), INTENT(OUT), DIMENSION(nlat,nphi,ksta:kend) :: vr,vt,vp
      COMPLEX(KIND=GP), POINTER, DIMENSION(:,:) :: c1,c2,c3
      REAL(KIND=GP)    :: ll
      INTEGER          :: k,lm
      LOGICAL          :: bret

      CALL gws%get_complex_tmp(c1,bret)
      CALL gws%get_complex_tmp(c2,bret)
      CALL gws%get_complex_tmp(c3,bret)
      CALL derivr(pol,c2,1,'r')
!$omp parallel do private (lm,ll)
      DO k = 1,nrc
         DO lm = lmsta,lmend
            ll = REAL(ell(lm)*(ell(lm)+1),KIND=GP)
            c1(lm,k) = ll*pol(lm,k)/r(k)**2
            c2(lm,k) = c2(lm,k)/r(k)
            c3(lm,k) = tor(lm,k)/r(k)
         END DO
      END DO
      CALL fftp2d_qst_to_vec(planfc,c1,c2,c3,vr,vt,vp,MPI_COMM_WORLD)
      CALL gws%free_complex_tmp(c1)
      CALL gws%free_complex_tmp(c2)
      CALL gws%free_complex_tmp(c3)

      RETURN
      END SUBROUTINE torpol_to_vec

!*****************************************************************
      SUBROUTINE vec_to_torpol(vr,vt,vp,pol,tor)
!-----------------------------------------------------------------
!
! W y Z en (lm,r) a partir de la velocidad en el espacio físico:
! analiza (u_r,u_theta,u_phi) con fftp2d_vec_to_qst y recupera
! W = r**2 Q/(l(l+1)) y Z = r T, con W = Z = 0 en l = 0 y en los
! puntos de la continuación (k > nr). La entrada se destruye.
! Usa tres temporarios complejos del pool.
!
! Parameters
!     vr,vt,vp: input matrices with u_r, u_theta and u_phi, in the
!               physical space (destroyed)
!     pol     : at the output contains W, in (lm,r)
!     tor     : at the output contains Z, in (lm,r)
!-----------------------------------------------------------------

      USE fprecision
      USE commtypes
      USE mpivars
      USE grid
      USE kes
      USE fft
      USE class_GWorkspace3D, ONLY: gws
      IMPLICIT NONE

      REAL(KIND=GP), INTENT(INOUT), DIMENSION(nlat,nphi,ksta:kend) :: vr,vt,vp
      COMPLEX(KIND=GP), INTENT(OUT), DIMENSION(lmsta:lmend,nrc)    :: pol,tor
      COMPLEX(KIND=GP), POINTER, DIMENSION(:,:) :: c1,c2,c3
      REAL(KIND=GP)    :: ll
      INTEGER          :: k,lm
      LOGICAL          :: bret

      CALL gws%get_complex_tmp(c1,bret)
      CALL gws%get_complex_tmp(c2,bret)
      CALL gws%get_complex_tmp(c3,bret)
      CALL fftp2d_vec_to_qst(planfc,vr,vt,vp,c1,c2,c3,MPI_COMM_WORLD)
!$omp parallel do private (lm,ll)
      DO k = 1,nrc
         DO lm = lmsta,lmend
            IF ((ell(lm).eq.0).OR.(k.gt.nr)) THEN
               pol(lm,k) = 0.0_GP
               tor(lm,k) = 0.0_GP
            ELSE
               ll = REAL(ell(lm)*(ell(lm)+1),KIND=GP)
               pol(lm,k) = r(k)**2*c1(lm,k)/ll
               tor(lm,k) = r(k)*c3(lm,k)
            ENDIF
         END DO
      END DO
      CALL gws%free_complex_tmp(c1)
      CALL gws%free_complex_tmp(c2)
      CALL gws%free_complex_tmp(c3)

      RETURN
      END SUBROUTINE vec_to_torpol
