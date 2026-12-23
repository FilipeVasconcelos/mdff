! MDFF parallel Molecular Dynamics ... For Fun
! Copyright (C) 2011  F. Vasconcelos
!
! This program is free software; you can redistribute it and/or
! modify it under the terms of the GNU General Public License
! as published by the Free Software Foundation; either version 2
! of the License, or (at your option) any later version.
!
! This program is distributed in the hope that it will be useful,
! but WITHOUT ANY WARRANTY; without even the implied warranty of
! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
! GNU General Public License for more details.
!
! You should have received a copy of the GNU General Public License
! along with this program; if not, WRITE to the Free Software
! Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
! ===== fmV =====

! ======= Hardware =======
#include "symbol.h"
!#define debug
!#define debug_ES_rec
! ======= Hardware =======

! *********************** MODULE field *****************************************
! Module related to force-field calculation
! ******************************************************************************
MODULE ewald_rec 

  USE constants,                        ONLY :  dp 
  USE mpimdff

  implicit none

CONTAINS

SUBROUTINE multipole_ES_rec ( u_rec , ef_rec, efg_rec , fx_rec , fy_rec , fz_rec , tau_rec , mu , theta , task , &
                              do_efield , do_efg , do_forces , do_stress , do_strucfact , use_ckrskr )

  USE constants,                ONLY :  tpi
  USE config,                   ONLY :  natm, rx ,ry, rz, qia, simu_cell
  USE coulomb,                  ONLY :  alphaES, km_coul
  USE io,                       ONLY :  stderr

  implicit none

  ! global
  real(kind=dp) :: u_rec
  real(kind=dp) :: ef_rec  (:,:)
  real(kind=dp) :: efg_rec (:,:,:)
  real(kind=dp) :: fx_rec  (:) , fy_rec (:) , fz_rec (:)
  real(kind=dp) :: tau_rec (:,:)
  real(kind=dp) :: mu      (:,:)
  real(kind=dp) :: theta   (:,:,:)
  logical       :: task(:), do_efield , do_efg , do_forces , do_stress , do_strucfact , use_ckrskr 

  ! local
  integer , parameter :: nblock = 256                 ! atoms treated together 
  integer           :: ia , ib , ia0 , nb , ik , ks , ke , n1 , n2 , n3 , i 
  real(kind=dp)     :: kx , ky , kz , Ak , str , kcoe
  real(kind=dp)     :: rR , rI , rMRx , rMRy , rMRz , rMIx , rMIy , rMIz
  real(kind=dp)     :: tpi_V , fpi_V , arg , xn ( 3 )
  real(kind=dp)     :: cxy , sxy , ckr , skr , k_dot_mu , recarg , recarg2
  real(kind=dp)     :: stx , sty , stz
  real(kind=dp)     :: tau_rec_tmp(3,3) 
  logical           :: ldip , lfield
  integer       , dimension (:,:) , allocatable :: kn             ! k = sum_i kn(i) b_i
  real(kind=dp) , dimension (:)   , allocatable :: rhonk_R , rhonk_I    
  real(kind=dp) , dimension (:,:) , allocatable :: mk_R , mk_I    ! dipole "density" M(k) 
  real(kind=dp) , dimension (:,:) , allocatable :: c1 , s1 , c2 , s2 , c3 , s3   ! exp ( i n b_i.r )
  real(kind=dp) , dimension ( nblock )     :: q , mx , my , mz
  real(kind=dp) , dimension ( nblock )     :: ex , ey , ez , gx , gy , gz
  real(kind=dp) , dimension ( nblock , 6 ) :: g

  ! =================
  !  some constants 
  ! =================
  tpi_V  = tpi    / simu_cell%omega  ! 2pi / V
  fpi_V  = tpi_V  * 2.0_dp           ! 4pi / V
  ldip   = task(2) .or. task(3) 
  lfield = do_efield .or. do_forces

  ! ==========================================================================
  !            reciprocal space part
  !
  !  the k vectors are k = n1 b1 + n2 b2 + n3 b3 : exp ( i k.r ) is the product
  !  of exp ( i n1 b1.r ) , exp ( i n2 b2.r ) and exp ( i n3 b3.r ) , stored for 
  !  all the n and calculated by recurrence. No COS or SIN for each k and atom.
  !
  !  the atoms are treated by blocks, small enough to keep these arrays in the
  !  cache of the processor : 
  !   1) rho(k) = sum_i ( q_i + i k.mu_i ) exp ( i k.r_i ) , all blocks
  !   2) energy and stress tensor from rho(k)
  !   3) field, field gradient and forces from rho(k) , all blocks
  ! ==========================================================================
  ks = km_coul%kpt_dec%istart 
  ke = km_coul%kpt_dec%iend
  allocate ( kn ( 3 , ks:ke ) , rhonk_R ( ks:ke ) , rhonk_I ( ks:ke ) )
  allocate ( mk_R ( 3 , ks:ke ) , mk_I ( 3 , ks:ke ) )
  allocate ( c1 ( nblock , -km_coul%kmax(1):km_coul%kmax(1) ) , s1 ( nblock , -km_coul%kmax(1):km_coul%kmax(1) ) )
  allocate ( c2 ( nblock , -km_coul%kmax(2):km_coul%kmax(2) ) , s2 ( nblock , -km_coul%kmax(2):km_coul%kmax(2) ) )
  allocate ( c3 ( nblock , -km_coul%kmax(3):km_coul%kmax(3) ) , s3 ( nblock , -km_coul%kmax(3):km_coul%kmax(3) ) )
  rhonk_R = 0.0_dp
  rhonk_I = 0.0_dp
  mk_R    = 0.0_dp
  mk_I    = 0.0_dp

  ! n_i = k.a_i / 2pi
  do ik = ks , ke
    do i = 1 , 3
      xn ( i ) = ( km_coul%kptx(ik) * simu_cell%A(1,i) + km_coul%kpty(ik) * simu_cell%A(2,i) + km_coul%kptz(ik) * simu_cell%A(3,i) ) / tpi
    enddo
    kn ( : , ik ) = NINT ( xn )
    if ( ANY ( ABS ( xn - kn ( : , ik ) ) .gt. 1.e-6_dp ) .or. ANY ( ABS ( kn ( : , ik ) ) .gt. km_coul%kmax ) ) then
      WRITE ( stderr , '(a,i8,3f12.6)' ) 'ERROR multipole_ES_rec : k vector is not a vector of the reciprocal lattice',ik,xn
      STOP
    endif
  enddo

  ! ==============================
  !  1) rho(k)
  ! ==============================
  do ia0 = 0 , natm - 1 , nblock
    nb = MIN ( nblock , natm - ia0 )
    CALL load_block 
    do ik = ks , ke
      kx = km_coul%kptx(ik)
      ky = km_coul%kpty(ik)
      kz = km_coul%kptz(ik)
      n1 = kn ( 1 , ik )
      n2 = kn ( 2 , ik )
      n3 = kn ( 3 , ik )
      rR = 0.0_dp 
      rI = 0.0_dp
      if ( .not. ldip ) then
        do ib = 1 , nb
          cxy = c1 ( ib , n1 ) * c2 ( ib , n2 ) - s1 ( ib , n1 ) * s2 ( ib , n2 )
          sxy = s1 ( ib , n1 ) * c2 ( ib , n2 ) + c1 ( ib , n1 ) * s2 ( ib , n2 )
          rR  = rR + q ( ib ) * ( cxy * c3 ( ib , n3 ) - sxy * s3 ( ib , n3 ) )
          rI  = rI + q ( ib ) * ( sxy * c3 ( ib , n3 ) + cxy * s3 ( ib , n3 ) )
        enddo
      else
        do ib = 1 , nb
          cxy = c1 ( ib , n1 ) * c2 ( ib , n2 ) - s1 ( ib , n1 ) * s2 ( ib , n2 )
          sxy = s1 ( ib , n1 ) * c2 ( ib , n2 ) + c1 ( ib , n1 ) * s2 ( ib , n2 )
          ckr = cxy * c3 ( ib , n3 ) - sxy * s3 ( ib , n3 )
          skr = sxy * c3 ( ib , n3 ) + cxy * s3 ( ib , n3 )
          k_dot_mu = mx ( ib ) * kx + my ( ib ) * ky + mz ( ib ) * kz
          rR  = rR + q ( ib ) * ckr - k_dot_mu * skr
          rI  = rI + q ( ib ) * skr + k_dot_mu * ckr
        enddo
        ! dipole "density" M(k) = sum_i mu_i exp(i k.r_i), needed by the stress tensor
        if ( do_stress ) then
          rMRx = 0.0_dp ; rMRy = 0.0_dp ; rMRz = 0.0_dp
          rMIx = 0.0_dp ; rMIy = 0.0_dp ; rMIz = 0.0_dp
          do ib = 1 , nb
            cxy  = c1 ( ib , n1 ) * c2 ( ib , n2 ) - s1 ( ib , n1 ) * s2 ( ib , n2 )
            sxy  = s1 ( ib , n1 ) * c2 ( ib , n2 ) + c1 ( ib , n1 ) * s2 ( ib , n2 )
            ckr  = cxy * c3 ( ib , n3 ) - sxy * s3 ( ib , n3 )
            skr  = sxy * c3 ( ib , n3 ) + cxy * s3 ( ib , n3 )
            rMRx = rMRx + mx ( ib ) * ckr
            rMRy = rMRy + my ( ib ) * ckr
            rMRz = rMRz + mz ( ib ) * ckr
            rMIx = rMIx + mx ( ib ) * skr
            rMIy = rMIy + my ( ib ) * skr
            rMIz = rMIz + mz ( ib ) * skr
          enddo
          mk_R ( 1 , ik ) = mk_R ( 1 , ik ) + rMRx
          mk_R ( 2 , ik ) = mk_R ( 2 , ik ) + rMRy
          mk_R ( 3 , ik ) = mk_R ( 3 , ik ) + rMRz
          mk_I ( 1 , ik ) = mk_I ( 1 , ik ) + rMIx
          mk_I ( 2 , ik ) = mk_I ( 2 , ik ) + rMIy
          mk_I ( 3 , ik ) = mk_I ( 3 , ik ) + rMIz
        endif
      endif
      rhonk_R ( ik ) = rhonk_R ( ik ) + rR
      rhonk_I ( ik ) = rhonk_I ( ik ) + rI
    enddo
  enddo

  ! ==============================
  !  2) energy and stress tensor
  ! ==============================
  do ik = ks , ke
    kx    = km_coul%kptx(ik)
    ky    = km_coul%kpty(ik)
    kz    = km_coul%kptz(ik)
    Ak    = km_coul%Ak(ik)
    kcoe  = km_coul%kcoe(ik) 
    str   = ( rhonk_R(ik) * rhonk_R(ik) + rhonk_I(ik) * rhonk_I(ik) ) * Ak  
    u_rec = u_rec + str
    if ( do_stress ) then
     ! stress tensor symmetric !
     ! keep it out from the ia loop ! stupid bug ! 
     tau_rec(1,1) = tau_rec(1,1) + ( 1.0_dp - kcoe * kx * kx ) * str
     tau_rec(1,2) = tau_rec(1,2) -            kcoe * kx * ky   * str
     tau_rec(1,3) = tau_rec(1,3) -            kcoe * kx * kz   * str
     tau_rec(2,1) = tau_rec(2,1) -            kcoe * ky * kx   * str
     tau_rec(2,2) = tau_rec(2,2) + ( 1.0_dp - kcoe * ky * ky ) * str
     tau_rec(2,3) = tau_rec(2,3) -            kcoe * ky * kz   * str
     tau_rec(3,1) = tau_rec(3,1) -            kcoe * kz * kx   * str
     tau_rec(3,2) = tau_rec(3,2) -            kcoe * kz * ky   * str
     tau_rec(3,3) = tau_rec(3,3) + ( 1.0_dp - kcoe * kz * kz ) * str
     ! ==============================================================================
     ! dipole contribution : rho(k) = sum_i ( q_i + i k.mu_i ) exp(i k.r_i) depends
     ! on k through k.mu_i. Under a strain eps, k -> ( 1 - eps ) k at fixed mu, so
     ! that - d ( Ak |rho(k)|^2 ) / d eps_ab gets the further term
     !        2 Ak k_b Re [ i M_a(k) conj(rho(k)) ] ,  M(k) = sum_i mu_i exp(i k.r_i)
     ! (same term as pv_tmp in CP2K ewald_methods_tb). It was missing, and the
     ! virial pressure of polarizable (PIM) systems depended on alphaES.
     ! ==============================================================================
     if ( ldip ) then
       stx = 2.0_dp * Ak * ( rhonk_I(ik) * mk_R ( 1 , ik ) - rhonk_R(ik) * mk_I ( 1 , ik ) )
       sty = 2.0_dp * Ak * ( rhonk_I(ik) * mk_R ( 2 , ik ) - rhonk_R(ik) * mk_I ( 2 , ik ) )
       stz = 2.0_dp * Ak * ( rhonk_I(ik) * mk_R ( 3 , ik ) - rhonk_R(ik) * mk_I ( 3 , ik ) )
       tau_rec(1,1) = tau_rec(1,1) + stx * kx
       tau_rec(1,2) = tau_rec(1,2) + stx * ky
       tau_rec(1,3) = tau_rec(1,3) + stx * kz
       tau_rec(2,1) = tau_rec(2,1) + sty * kx
       tau_rec(2,2) = tau_rec(2,2) + sty * ky
       tau_rec(2,3) = tau_rec(2,3) + sty * kz
       tau_rec(3,1) = tau_rec(3,1) + stz * kx
       tau_rec(3,2) = tau_rec(3,2) + stz * ky
       tau_rec(3,3) = tau_rec(3,3) + stz * kz
     endif
    endif
  enddo

  ! ==============================
  !  3) field, field gradient, forces
  ! ==============================
  do ia0 = 0 , natm - 1 , nblock
    if ( .not. ( lfield .or. do_efg ) ) exit
    nb = MIN ( nblock , natm - ia0 )
    CALL load_block 
    ex = 0.0_dp ; ey = 0.0_dp ; ez = 0.0_dp
    gx = 0.0_dp ; gy = 0.0_dp ; gz = 0.0_dp
    g  = 0.0_dp
    do ik = ks , ke
      kx = km_coul%kptx(ik)
      ky = km_coul%kpty(ik)
      kz = km_coul%kptz(ik)
      n1 = kn ( 1 , ik )
      n2 = kn ( 2 , ik )
      n3 = kn ( 3 , ik )
      rR = km_coul%Ak(ik) * rhonk_R(ik)
      rI = km_coul%Ak(ik) * rhonk_I(ik)
      ! electric field 
      if ( lfield ) then
        do ib = 1 , nb
          cxy = c1 ( ib , n1 ) * c2 ( ib , n2 ) - s1 ( ib , n1 ) * s2 ( ib , n2 )
          sxy = s1 ( ib , n1 ) * c2 ( ib , n2 ) + c1 ( ib , n1 ) * s2 ( ib , n2 )
          recarg = rI * ( cxy * c3 ( ib , n3 ) - sxy * s3 ( ib , n3 ) ) - rR * ( sxy * c3 ( ib , n3 ) + cxy * s3 ( ib , n3 ) )
          ex ( ib ) = ex ( ib ) - kx * recarg
          ey ( ib ) = ey ( ib ) - ky * recarg
          ez ( ib ) = ez ( ib ) - kz * recarg
        enddo
      endif
      ! forces on the dipoles
      if ( do_forces .and. ldip ) then
        do ib = 1 , nb
          cxy = c1 ( ib , n1 ) * c2 ( ib , n2 ) - s1 ( ib , n1 ) * s2 ( ib , n2 )
          sxy = s1 ( ib , n1 ) * c2 ( ib , n2 ) + c1 ( ib , n1 ) * s2 ( ib , n2 )
          recarg2  = rR * ( cxy * c3 ( ib , n3 ) - sxy * s3 ( ib , n3 ) ) + rI * ( sxy * c3 ( ib , n3 ) + cxy * s3 ( ib , n3 ) )
          k_dot_mu = ( mx ( ib ) * kx + my ( ib ) * ky + mz ( ib ) * kz ) * recarg2
          gx ( ib ) = gx ( ib ) + kx * k_dot_mu
          gy ( ib ) = gy ( ib ) + ky * k_dot_mu
          gz ( ib ) = gz ( ib ) + kz * k_dot_mu
        enddo
      endif
      ! electric field gradient
      if ( do_efg ) then
        do ib = 1 , nb
          cxy = c1 ( ib , n1 ) * c2 ( ib , n2 ) - s1 ( ib , n1 ) * s2 ( ib , n2 )
          sxy = s1 ( ib , n1 ) * c2 ( ib , n2 ) + c1 ( ib , n1 ) * s2 ( ib , n2 )
          recarg2 = rR * ( cxy * c3 ( ib , n3 ) - sxy * s3 ( ib , n3 ) ) + rI * ( sxy * c3 ( ib , n3 ) + cxy * s3 ( ib , n3 ) )
          g ( ib , 1 ) = g ( ib , 1 ) + kx * kx * recarg2
          g ( ib , 2 ) = g ( ib , 2 ) + ky * ky * recarg2
          g ( ib , 3 ) = g ( ib , 3 ) + kz * kz * recarg2
          g ( ib , 4 ) = g ( ib , 4 ) + kx * ky * recarg2
          g ( ib , 5 ) = g ( ib , 5 ) + kx * kz * recarg2
          g ( ib , 6 ) = g ( ib , 6 ) + ky * kz * recarg2
        enddo
      endif
    enddo
    do ib = 1 , nb
      ia = ia0 + ib
      if ( do_efield ) then
        ef_rec ( 1 , ia ) = ef_rec ( 1 , ia ) + ex ( ib )
        ef_rec ( 2 , ia ) = ef_rec ( 2 , ia ) + ey ( ib )
        ef_rec ( 3 , ia ) = ef_rec ( 3 , ia ) + ez ( ib )
      endif
      if ( do_forces ) then
        fx_rec ( ia ) = fx_rec ( ia ) + q ( ib ) * ex ( ib ) + gx ( ib )
        fy_rec ( ia ) = fy_rec ( ia ) + q ( ib ) * ey ( ib ) + gy ( ib )
        fz_rec ( ia ) = fz_rec ( ia ) + q ( ib ) * ez ( ib ) + gz ( ib )
      endif
      if ( do_efg ) then
        efg_rec ( 1 , 1 , ia ) = efg_rec ( 1 , 1 , ia ) + g ( ib , 1 )
        efg_rec ( 2 , 2 , ia ) = efg_rec ( 2 , 2 , ia ) + g ( ib , 2 )
        efg_rec ( 3 , 3 , ia ) = efg_rec ( 3 , 3 , ia ) + g ( ib , 3 )
        efg_rec ( 1 , 2 , ia ) = efg_rec ( 1 , 2 , ia ) + g ( ib , 4 )
        efg_rec ( 1 , 3 , ia ) = efg_rec ( 1 , 3 , ia ) + g ( ib , 5 )
        efg_rec ( 2 , 3 , ia ) = efg_rec ( 2 , 3 , ia ) + g ( ib , 6 )
      endif
    enddo
  enddo

  ! "half" mesh
  u_rec   = u_rec   * 2.0_dp
  if ( do_efield ) ef_rec  = ef_rec  * 2.0_dp
  if ( do_efg    ) efg_rec = efg_rec * 2.0_dp
  if ( do_forces ) then
    fx_rec  = fx_rec  * 2.0_dp
    fy_rec  = fy_rec  * 2.0_dp
    fz_rec  = fz_rec  * 2.0_dp
  endif
  if ( do_stress) tau_rec = tau_rec * 2.0_dp

  CALL MPI_ALL_REDUCE_DOUBLE_SCALAR ( u_rec )
  if ( do_efield ) then
    CALL MPI_ALL_REDUCE_DOUBLE ( ef_rec(1,:) , natm )
    CALL MPI_ALL_REDUCE_DOUBLE ( ef_rec(2,:) , natm )
    CALL MPI_ALL_REDUCE_DOUBLE ( ef_rec(3,:) , natm )
  endif
  if ( do_efg ) then
    CALL MPI_ALL_REDUCE_DOUBLE ( efg_rec ( 1 , 1 , : ) , natm )
    CALL MPI_ALL_REDUCE_DOUBLE ( efg_rec ( 2 , 2 , : ) , natm )
    CALL MPI_ALL_REDUCE_DOUBLE ( efg_rec ( 3 , 3 , : ) , natm )
    CALL MPI_ALL_REDUCE_DOUBLE ( efg_rec ( 1 , 2 , : ) , natm )
    CALL MPI_ALL_REDUCE_DOUBLE ( efg_rec ( 1 , 3 , : ) , natm )
    CALL MPI_ALL_REDUCE_DOUBLE ( efg_rec ( 2 , 3 , : ) , natm )
  endif
  if ( do_forces ) then
    CALL MPI_ALL_REDUCE_DOUBLE ( fx_rec , natm )
    CALL MPI_ALL_REDUCE_DOUBLE ( fy_rec , natm )
    CALL MPI_ALL_REDUCE_DOUBLE ( fz_rec , natm )
  endif
  if ( do_stress ) then
    CALL MPI_ALL_REDUCE_DOUBLE ( tau_rec ( 1 , : ) , 3 )
    CALL MPI_ALL_REDUCE_DOUBLE ( tau_rec ( 2 , : ) , 3 )
    CALL MPI_ALL_REDUCE_DOUBLE ( tau_rec ( 3 , : ) , 3 )
  endif

  ! Symmetrize the tensor
  if ( do_stress ) then
       tau_rec_tmp  = tau_rec
       tau_rec(1,2) = (tau_rec_tmp(1,2) + tau_rec_tmp(2,1))*0.5_dp
       tau_rec(1,3) = (tau_rec_tmp(1,3) + tau_rec_tmp(3,1))*0.5_dp
       tau_rec(2,3) = (tau_rec_tmp(2,3) + tau_rec_tmp(3,2))*0.5_dp
       tau_rec(2,1) = tau_rec(1,2)
       tau_rec(3,1) = tau_rec(1,3)
       tau_rec(3,2) = tau_rec(2,3)
  endif

  ! ======================================================
  ! remark on the unit :
  ! 1/(4*pi*epislon_0) = 1 => epsilon_0 = 1/4pi
  ! ======================================================
  u_rec   =   u_rec   * tpi_V
  if ( do_efield ) ef_rec  =   ef_rec  * fpi_V 
  if ( do_efg    ) efg_rec =   efg_rec * fpi_V
  if ( do_stress ) tau_rec =   tau_rec * tpi_V / simu_cell%omega
  if ( do_forces ) then
    fx_rec  =   fx_rec  * fpi_V
    fy_rec  =   fy_rec  * fpi_V
    fz_rec  =   fz_rec  * fpi_V
  endif

  deallocate ( kn , rhonk_R , rhonk_I , mk_R , mk_I )
  deallocate ( c1 , s1 , c2 , s2 , c3 , s3 )

  return

CONTAINS

  ! charges, dipoles and exp ( i n b.r ) of the atoms ia0 + 1 to ia0 + nb
  SUBROUTINE load_block

    integer :: jb

    do jb = 1 , nb
      q  ( jb ) = qia ( ia0 + jb )
      mx ( jb ) = mu ( 1 , ia0 + jb )
      my ( jb ) = mu ( 2 , ia0 + jb )
      mz ( jb ) = mu ( 3 , ia0 + jb )
    enddo
    CALL phases ( 1 , km_coul%kmax(1) , c1 , s1 )
    CALL phases ( 2 , km_coul%kmax(2) , c2 , s2 )
    CALL phases ( 3 , km_coul%kmax(3) , c3 , s3 )

  END SUBROUTINE load_block

  ! c + i s = exp ( i n b_dir.r ) for n = - nmax , nmax 
  SUBROUTINE phases ( dir , nmax , c , s )

    integer , intent(in) :: dir , nmax
    real(kind=dp)        :: c ( nblock , -nmax:nmax ) , s ( nblock , -nmax:nmax )
    integer :: jb , n

    c ( : , 0 ) = 1.0_dp
    s ( : , 0 ) = 0.0_dp
    if ( nmax .eq. 0 ) return
    do jb = 1 , nb
      arg = tpi * ( rx ( ia0 + jb ) * simu_cell%B(1,dir) + ry ( ia0 + jb ) * simu_cell%B(2,dir) + rz ( ia0 + jb ) * simu_cell%B(3,dir) )
      c ( jb , 1 ) = COS ( arg )
      s ( jb , 1 ) = SIN ( arg )
    enddo
    do n = 2 , nmax
      do jb = 1 , nb
        c ( jb , n ) = c ( jb , n-1 ) * c ( jb , 1 ) - s ( jb , n-1 ) * s ( jb , 1 )
        s ( jb , n ) = s ( jb , n-1 ) * c ( jb , 1 ) + c ( jb , n-1 ) * s ( jb , 1 )
      enddo
    enddo
    do n = 1 , nmax
      do jb = 1 , nb
        c ( jb , -n ) =   c ( jb , n )
        s ( jb , -n ) = - s ( jb , n )
      enddo
    enddo

  END SUBROUTINE phases


END SUBROUTINE multipole_ES_rec


END MODULE ewald_rec 
! ===== fmV =====

