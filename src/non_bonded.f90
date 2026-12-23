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
!#define debug_ES
!#define debug_ES_field_forces
!#define debug_ES_energy
!#define debug_ES_stress
!#define debug_ES_efg
!#define debug_ES_dir
!#define debug_scf_pola
!#define debug_wfc
!#define debug_morse
!#define debug_nmlj
!#define debug_nmlj_pbc
!#define debug_quadratic
!#define debug_para
!#define debug_mu
!#define debug_cg
!#define debug_extrapolate
!#define debug_print_dipff_scf
!#define debug_scf_kO_inner
! ======= Hardware =======

! *********************** MODULE non_bonded *****************************************
! Module related to force-field calculation
! ******************************************************************************
MODULE non_bonded 

  USE constants,                        ONLY :  dp 
  USE config,                           ONLY :  ntypemax 
  !USE kspace,                           ONLY :  kmesh 
  USE io,                               ONLY :  ionode, stdin, stdout, ioprintnode
  !USE tensors_rk,                       ONLY :  interaction_dd
  USE mpimdff

  implicit none

  integer :: cccc=0
  logical, PRIVATE :: symmetric_pot
  logical, SAVE     :: lKA               ! use Kob-Andersen model for BMLJ                        

  character(len=60) :: ctrunc                                                     ! truncation of nmlj
  character(len=60) :: ctrunc_allowed(3)                                          ! truncation of nmlj 
  data                 ctrunc_allowed / 'notrunc', 'linear' , 'quadratic' /       ! see initialize_param_nmlj
  integer           :: trunc                                                      ! integer definition of truncation 

  ! ============================================================  
  !                         Lennard - Jones
  ! ============================================================  
  !
  !              eps    /    / sigma*\ q         / sigma*\ p  \
  !     V  =   ------- |  p | ------- |   -  q  | ------- |    |      sigma* = 2^(1/6)*sigma
  !             q - p   \    \   r   /           \   r   /    /
  !
  ! main parameters
  real(kind=dp) :: qlj     ( ntypemax , ntypemax )
  real(kind=dp) :: plj     ( ntypemax , ntypemax )
  real(kind=dp) :: epslj   ( ntypemax , ntypemax )
  real(kind=dp) :: sigmalj ( ntypemax , ntypemax )
  real(kind=dp) :: rcutsq  ( ntypemax , ntypemax )  
  real(kind=dp) :: sigsq   ( ntypemax , ntypemax ) 
  real(kind=dp) :: epsp    ( ntypemax , ntypemax )
  real(kind=dp) :: fc      ( ntypemax , ntypemax )
  real(kind=dp) :: uc      ( ntypemax , ntypemax )
  real(kind=dp) :: uc1     ( ntypemax , ntypemax )
  real(kind=dp) :: uc2     ( ntypemax , ntypemax )
  real(kind=dp) :: testtab ( ntypemax , ntypemax )

  ! ============================================================  
  !                            Morse
  ! ============================================================  
  !
  !     V  =  
  !
  !
  ! main parameters
  real(kind=dp) :: rhomor  ( ntypemax , ntypemax )
  real(kind=dp) :: epsmor  ( ntypemax , ntypemax )
  real(kind=dp) :: sigmamor( ntypemax , ntypemax )
  real(kind=dp) :: rs      ( ntypemax , ntypemax )
  real(kind=dp) :: fm      ( ntypemax , ntypemax )

  ! ============================================================  
  !                            BMHFTD
  ! ============================================================  
  !
  !     V  =   A*exp(-B*r) - f_6*(r) C      f_8(r)*D      f_order(r)=1-exp(-BD * r) * \sum_{k=0}^order (BD * r)^k / k! 
  !                         -----------  - ----------
  !                            r ^ 6         r ^ 8
  !
  ! main parameters
  real(kind=dp) :: Abmhftd  ( ntypemax , ntypemax )
  real(kind=dp) :: Bbmhftd  ( ntypemax , ntypemax )
  real(kind=dp) :: Cbmhftd  ( ntypemax , ntypemax )
  real(kind=dp) :: Dbmhftd  ( ntypemax , ntypemax )
  real(kind=dp) :: BDbmhftd ( ntypemax , ntypemax )
  real(kind=dp) :: D24bmhft ( ntypemax , ntypemax )   ! short-range wall D24 / r^24 (eV A^24, CHIK)
  logical       :: lsmooth_bmhft                      ! shift + smoothing (V(r)-V(rc)) exp(-gamma2/(r-rc)^2) (CHIK)
  real(kind=dp) :: gamma2_bmhft                       ! gamma^2 of the smoothing function (A^2)
  real(kind=dp) :: ucut_bmhft ( ntypemax , ntypemax ) ! V(rc) used by the shift


CONTAINS

! *********************** SUBROUTINE non_bonded_init ********************************
! non bonded force field initialisation
! ******************************************************************************
SUBROUTINE non_bonded_init

!  USE control,                  ONLY :  calc , lnmlj , lcoulomb , lmorse , longrange, lnon_bonded

  implicit none

  ! local
  character(len=132)    :: filename
  integer               :: ioerr

  namelist /non_bondedtag/               &
                         lKA           , &       
                         ctrunc        , &
                         symmetric_pot , &
                         qlj           , & 
                         plj           , & 
                         sigmalj       , &
                         epslj         , &
                         sigmamor      , &
                         epsmor        , &
                         rhomor        , &
                         Abmhftd       , &
                         Bbmhftd       , &
                         Cbmhftd       , &
                         Dbmhftd       , &
                         BDbmhftd      , &
                         D24bmhft      , &
                         lsmooth_bmhft , &
                         gamma2_bmhft


  ! ================================
  ! defaults values for non bonded tags 
  ! ================================
  CALL non_bonded_default_tag

  ! ================================
  ! read non_bonded tags
  ! ================================
  CALL getarg (1,filename)
  OPEN ( stdin , file = filename)
    READ ( stdin , non_bondedtag, iostat=ioerr)
    if ( ioerr .lt. 0 )  then
      io_node WRITE ( stdout, '(a)') 'ERROR reading input_file : non_bondedtag section is absent'
      STOP
    elseif ( ioerr .gt. 0 )  then
      io_node WRITE ( stdout, '(a,i8)') 'ERROR reading input_file : non_bondedtag wrong tag',ioerr
      STOP
    endif
  CLOSE ( stdin )

  ! ================================
  ! check non_bonded tags values
  ! ================================
  CALL non_bonded_check_tag

  ! ================================
  ! initialize constant parameters
  ! ================================
  CALL initialize_param_non_bonded

  ! ================================
  !  print non_bonded info
  ! ================================
  CALL non_bonded_print_info(stdout)

END SUBROUTINE non_bonded_init


! *********************** SUBROUTINE non_bonded_default_tag *************************
! set default values to non_bonded tags
! ******************************************************************************
SUBROUTINE non_bonded_default_tag

  implicit none

  ! =================
  !  default values
  ! =================

  ctrunc        = 'notrunc' 
  symmetric_pot = .true.

  ! LJ
  lKA           = .false.
  epslj         = 0.0_dp
  sigmalj       = 0.0_dp
  qlj           = 12.0_dp
  plj           = 6.0_dp

  ! morse
  epsmor        = 0.0_dp 
  sigmamor      = 0.0_dp 
  rhomor        = 0.0_dp 

  ! bmhftd
  Abmhftd  = 0.0_dp 
  Bbmhftd  = 0.0_dp
  Cbmhftd  = 0.0_dp
  Dbmhftd  = 0.0_dp
  BDbmhftd = 0.0_dp
  D24bmhft = 0.0_dp
  lsmooth_bmhft = .false.
  gamma2_bmhft  = 0.05_dp

  return

END SUBROUTINE non_bonded_default_tag


! *********************** SUBROUTINE non_bonded_check_tag ***************************
! check non_bonded tag values
! ******************************************************************************
SUBROUTINE non_bonded_check_tag

  USE control,                  ONLY :  lbmhftd , lbmhft , lcoulomb
  USE config,                   ONLY :  ntype , natm , dipia
  USE tt_damp,                  ONLY :  maximum_of_TT_expansion , get_TT_damp

  implicit none

  ! local
  integer :: i, it, it2
  logical :: ldamp , ldip, lqua, lqch

  ! ========
  !  ctrunc
  ! ========
  CALL check_allowed_tags ( size ( ctrunc_allowed ), ctrunc_allowed, ctrunc, 'in non_bondedtag','ctrunc' ) 

  if ( ctrunc .eq. 'notrunc'   ) trunc = 0
  if ( ctrunc .eq. 'linear'    ) trunc = 1
  if ( ctrunc .eq. 'quadratic' ) trunc = 2

  ! =================================================
  !  KOB-ANDERSEN MODEL --- PhysRevE 51-4626 (1995) 
  ! =================================================
  if ( lKA .and. ntype .ne. 2 ) then
    io_node WRITE ( stdout , '(a)' ) 'ERROR non_bondedtag lKA should be used with 2 differents types'
    STOP 
  endif
  if ( lKA ) then
    sigmalj ( 1 , 1 ) = 1.0_dp
    sigmalj ( 2 , 2 ) = 0.88_dp
    sigmalj ( 1 , 2 ) = 0.8_dp
    sigmalj ( 2 , 1 ) = 0.8_dp
    epslj   ( 1 , 1 ) = 1.0_dp
    epslj   ( 2 , 2 ) = 0.5_dp
    epslj   ( 1 , 2 ) = 1.5_dp
    epslj   ( 2 , 1 ) = 1.5_dp
  endif

  ! =================================================
  ! symetrization of input potentials !
  ! =================================================
  if ( symmetric_pot ) then
    do it = 1 , ntype
      ! nmlj
      epslj   (:,it)   = epslj   (it,:) 
      sigmalj (:,it)   = sigmalj (it,:)
      plj     (:,it)   = plj     (it,:)
      qlj     (:,it)   = qlj     (it,:)
      ! bmhftd
      Abmhftd(:,it)  = Abmhftd(it,:)
      Bbmhftd(:,it)  = Bbmhftd(it,:)
      Cbmhftd(:,it)  = Cbmhftd(it,:)
      Dbmhftd(:,it)  = Dbmhftd(it,:)
      BDbmhftd(:,it) = BDbmhftd(it,:)
      D24bmhft(:,it) = D24bmhft(it,:)
      epsmor  (:,it) = epsmor  (it,:)
      sigmamor(:,it) = sigmamor(it,:)
      rhomor  (:,it) = rhomor  (it,:)
    enddo
  endif

  if ( lbmhftd ) CALL get_TT_damp

  if ( lsmooth_bmhft .and. gamma2_bmhft .le. 0.0_dp ) then
    io_node WRITE ( stdout , '(a)' ) 'ERROR non_bondedtag : gamma2_bmhft should be > 0 with lsmooth_bmhft'
    STOP
  endif

  return 

END SUBROUTINE non_bonded_check_tag

! *********************** SUBROUTINE non_bonded_print_info ***************************
! ******************************************************************************
SUBROUTINE non_bonded_print_info(kunit)

  USE control,  ONLY :  lnmlj, lmorse, lbmhft, lbmhftd, cutshortrange, lreducedN
  USE config,   ONLY :  ntype, atypei
  USE thermodynamic,    ONLY :  u_tail,ptail,pvtail

  implicit none

  ! global
  integer            :: kunit

  !local 
  integer            :: it1 , it2 


  if ( ionode ) then
    separator(kunit)    
    blankline(kunit)
    WRITE ( kunit ,'(a)')               'NON BONDED MODULE ... WELCOME'
    blankline(kunit)
    lseparator(kunit,61) 
    ! =================================
    !     SHORT RANGE INTERACTIONS 
    ! =================================
    !       LENNARD-JONES
    ! =================================
    if ( lnmlj )       then     
      lseparator(kunit,61) 
      WRITE ( kunit ,'(a)')             'lennard-jones           '
      lseparator(kunit,61) 
      blankline(kunit)
      WRITE ( kunit ,'(a)')             '       eps    /    / sigma* \ q       / sigma*  \ p  |'
      WRITE ( kunit ,'(a)')             ' V = ------- |  p | ------- |    - q | -------- |    |'   
      WRITE ( kunit ,'(a)')             '      q - p   \    \   r    /         \    r    /    /'
      blankline(kunit)
      WRITE ( kunit ,'(a,f10.5)')       'cutoff      = ',cutshortrange
      WRITE ( kunit ,'(a,a)')           'truncation  = ',ctrunc
      if ( .not. lreducedN ) &
      WRITE ( kunit ,'(a,2f20.9)')      'long range correction (energy)   : ',u_tail
      WRITE ( kunit ,'(a,2f20.9)')      'long range correction (pressure) : ',ptail
      WRITE ( kunit ,'(a,2f20.9)')      'long range correction (pvirial)  : ',pvtail
      blankline(kunit)
      blankline(kunit)
      do it1 = 1 , ntype
        do it2 = it1 , ntype 
          lseparator(kunit,61) 
          WRITE ( kunit ,'(a,a,a,a)')   atypei(it1),'-',atypei(it2),' interactions:'    
          lseparator(kunit,61) 
          if ( it1 .eq. it2 ) then
            WRITE ( kunit ,100)         'sigma                                = ',sigmalj ( it1 , it2 )
            WRITE ( kunit ,100)         'eps                                  = ',epslj   ( it1 , it2 )
            WRITE ( kunit ,100)         'q                                    = ',qlj     ( it1 , it2 )
            WRITE ( kunit ,100)         'p                                    = ',plj     ( it1 , it2 )
          else
            WRITE ( kunit ,110)         'sigma                                = ',sigmalj ( it1 , it2 ) , '( ',sigmalj ( it2 , it1 ), ' )' 
            WRITE ( kunit ,110)         'eps                                  = ',epslj   ( it1 , it2 ) , '( ',epslj   ( it2 , it1 ), ' )'
            WRITE ( kunit ,110)         'q                                    = ',qlj     ( it1 , it2 ) , '( ',qlj     ( it2 , it1 ), ' )'
            WRITE ( kunit ,110)         'p                                    = ',plj     ( it1 , it2 ) , '( ',plj     ( it2 , it1 ), ' )'
          endif
          if ( trunc .eq. 1 ) then
            WRITE ( kunit ,'(a,f10.5)') 'shift correction (linear)            : ',uc(it1,it2)
          else if ( trunc .eq. 2 ) then
            WRITE ( kunit ,'(a,2f10.5)')'shift correction (quadratic)         : ',uc(it1,it2),uc2(it1,it2)
          endif
        enddo
      enddo
    endif
    ! =================================
    !      BUCKINGHAM - MORSE 
    ! =================================
    if ( lmorse )       then
      blankline(kunit)
      lseparator(kunit,61)
      WRITE ( kunit ,'(a)')             'Morse  potential'
      lseparator(kunit,61)
      blankline(kunit)
      WRITE ( kunit ,'(a)')             ' V = eps * exp ( -2 rho ( r - sigma ) ) - 2 eps * exp ( -rho ( r - sigma) ) '
      do it1 = 1 , ntype
        do it2 = it1 , ntype
          lseparator(kunit,61)
          WRITE ( kunit ,'(a,a,a,a)')   atypei(it1),'-',atypei(it2),' interactions:'
          lseparator(kunit,61)
          if ( it1 .eq. it2 ) then
            WRITE ( kunit ,100)         'sigma                                = ',sigmamor ( it1 , it2 )
            WRITE ( kunit ,100)         'eps                                  = ',epsmor   ( it1 , it2 )
            WRITE ( kunit ,100)         'rho                                  = ',rhomor   ( it1 , it2 )
          else
            WRITE ( kunit ,110)         'sigma                                = ',sigmamor ( it1 , it2 ) , '( ',sigmamor ( it2 , it1 ), ' )'
            WRITE ( kunit ,110)         'eps                                  = ',epsmor   ( it1 , it2 ) , '( ',epsmor   ( it2 , it1 ), ' )'
            WRITE ( kunit ,110)         'rho                                  = ',rhomor   ( it1 , it2 ) , '( ',rhomor   ( it2 , it1 ), ' )'
          endif
        enddo
      enddo
    endif
    if ( lbmhftd .or. lbmhft ) then
      blankline(kunit)
      lseparator(kunit,61)
      WRITE ( kunit ,'(a)')             'BMHFTD potential'
      WRITE ( kunit ,'(a)')             'Born-Mayer-Huggins-Fumi-Tosi + Damping'
      lseparator(kunit,61)
      blankline(kunit)
      WRITE ( kunit ,'(a)')             '                                  C              D  '
      WRITE ( kunit ,'(a)')             ' V = A  exp ( - B  r ) - f_6(r) ----- - f_8(r) -----'
      WRITE ( kunit ,'(a)')             '                                 r^6            r^8 '
      blankline(kunit)
      WRITE ( kunit ,'(a)')             '                             n                      '
      WRITE ( kunit ,'(a)')             '                            ----   (BD * r)^k       '
      WRITE ( kunit ,'(a)')             ' f_n(r) = 1 - exp(-BD r ) * \     ------------      '
      WRITE ( kunit ,'(a)')             '                            /___       k!           '
      WRITE ( kunit ,'(a)')             '                             k=0                    '
      blankline(kunit)
      WRITE ( kunit ,'(a)')             ' + D24 / r^24 (short-range wall, if D24 /= 0)        '
      if ( lsmooth_bmhft ) then
      blankline(kunit)
      WRITE ( kunit ,'(a)')             ' shifted and smoothed (CHIK, EPL 82, 17001 (2008)) : '
      WRITE ( kunit ,'(a)')             ' V_s(r) = ( V(r) - V(rc) ) exp ( - gamma2 / (r - rc)^2 )'
      WRITE ( kunit ,100)               'gamma2 (A^2)                     = ',gamma2_bmhft
      endif
      blankline(kunit)
      do it1 = 1 , ntype
        do it2 = it1 , ntype
          lseparator(kunit,61)
          WRITE ( kunit ,'(a,a,a,a)')   atypei(it1),'-',atypei(it2),' interactions:'
          lseparator(kunit,61)
          if ( it1 .eq. it2 ) then
            WRITE ( kunit ,100)         'A                                = ',Abmhftd ( it1 , it2 )
            WRITE ( kunit ,100)         'B                                = ',Bbmhftd ( it1 , it2 )
            WRITE ( kunit ,100)         'C                                = ',Cbmhftd ( it1 , it2 )
            WRITE ( kunit ,100)         'D                                = ',Dbmhftd ( it1 , it2 )
            if ( lbmhftd ) &
            WRITE ( kunit ,100)         'BD                               = ',BDbmhftd ( it1 , it2 )
            WRITE ( kunit ,100)         'D24                              = ',D24bmhft ( it1 , it2 )
          else
            WRITE ( kunit ,110)         'A                                = ',Abmhftd ( it1 , it2 ) , '( ', Abmhftd ( it2 , it1 ), ' )'
            WRITE ( kunit ,110)         'B                                = ',Bbmhftd ( it1 , it2 ) , '( ', Bbmhftd ( it2 , it1 ), ' )'
            WRITE ( kunit ,110)         'C                                = ',Cbmhftd ( it1 , it2 ) , '( ', Cbmhftd ( it2 , it1 ), ' )'
            WRITE ( kunit ,110)         'D                                = ',Dbmhftd ( it1 , it2 ) , '( ', Dbmhftd ( it2 , it1 ), ' )'
            if ( lbmhftd ) &
            WRITE ( kunit ,110)         'BD                               = ',BDbmhftd ( it1 , it2 ), '( ', BDbmhftd ( it2 , it1 ), ' )'
            WRITE ( kunit ,110)         'D24                              = ',D24bmhft ( it1 , it2 ) , '( ', D24bmhft ( it2 , it1 ), ' )'
          endif
        enddo
      enddo
    endif


    blankline(kunit)
    blankline(kunit)
    separator(kunit)
    blankline(kunit)

  endif

    return

100 FORMAT(a,e16.8)
110 FORMAT(a,e16.8,a,e16.8,a) 

END SUBROUTINE non_bonded_print_info

! *********************** SUBROUTINE initialize_param_non_bonded ***************
! initialisation of principal parameters for lennard-jones and morse potentials
! ******************************************************************************
SUBROUTINE initialize_param_non_bonded

  USE constants,                ONLY :  tpi , press_unit
  USE config,                   ONLY :  ntypemax , natm , natmi , rhoN , atype , itype  , ntype , simu_cell
  USE control,                  ONLY :  skindiff , cutshortrange , calc
  USE thermodynamic,            ONLY :  u_tail,ptail,pvtail

  implicit none

  ! local
  integer :: it,jt
  real(kind=dp) :: one13, one16, two16, rskinmax
  real(kind=dp) :: rcut3 ( ntypemax , ntypemax )
  real(kind=dp) :: rskin ( ntypemax , ntypemax ) 
  real(kind=dp) :: rskinsq ( ntypemax , ntypemax ) 
  real(kind=dp) :: ut ( ntypemax , ntypemax ) 
  real(kind=dp) :: pt ( ntypemax , ntypemax ) 

  real(kind=dp) :: rcut ( ntype , ntype ) 
  real(kind=dp) :: ppqq ( ntype , ntype )
  real(kind=dp) :: pp ( ntype , ntype )
  real(kind=dp) :: qq ( ntype , ntype )
  real(kind=dp) :: pp3 ( ntype , ntype ) 
  real(kind=dp) :: qq3 ( ntype , ntype ) 
  real(kind=dp) :: sr2 ( ntype , ntype ) 
  real(kind=dp) :: sr ( ntype , ntype ) 
  real(kind=dp) :: srp ( ntype , ntype ) 
  real(kind=dp) :: srq ( ntype , ntype ) 
  real(kind=dp) :: wcut ( 1 )

  rskinmax = 0.0_dp
  u_tail    = 0.0_dp
  ptail    = 0.0_dp
  rcut3    = 0.0_dp
  rcut     = 0.0_dp
  rskin    = 0.0_dp
  rskinsq  = 0.0_dp
  ut       = 0.0_dp
  ppqq     = 0.0_dp
  pp       = 0.0_dp
  qq       = 0.0_dp
  sr2      = 0.0_dp
  sr       = 0.0_dp
  srp      = 0.0_dp
  srq      = 0.0_dp
  
  do it = 1 , ntype
    do jt = 1 , ntype
      pp ( it , jt ) = plj ( it , jt ) 
      qq ( it , jt ) = qlj ( it , jt ) 
    enddo
  enddo
  pp3 = pp - 3.0_dp
  qq3 = qq - 3.0_dp

  one13 = (1.0_dp / 3.0_dp)
  one16 = (1.0_dp / 6.0_dp)
  two16 = 2.0_dp **  one16

  ! ==================================================================================================
  ! TAIL ( checked september 2011) :
  ! be careful two minus are vanishing
  !
  !     2 pi rc^3 espilon NA NB    /     p         / sigma* \ q           q         / sigma*  \ p  \
  !    -------------------------- |  ----------   | ------- |    --   ----------   | -------- |    |
  !         ( q - p )   V          \ ( q - 3 )     \   rc   /          ( p - 3 )    \  rc     /    /
  !
  !  virial the same with qp in the first term
  !
  ! rskinmax ??????
  ! ==================================================================================================
  
  
  ! ==================================================================================================
  !  simple truncation  
  !
  !  ctrunc = 'linear'
  !  trunc = 1 
  !
  !
  !           eps    /    / sigma* \ q         / sigma* \ p  \
  !  V  =   ------- |  p | ------- |    -  q  | --------|    |   -  c1   with  sigma* = 2^(1/6)*sigma
  !          q - p   \    \   r    /           \    r   /    /
  !
  ! 
  !          eps      /     /  sigma* \ q        /  sigma* \ p  \
  !  c1 = ---------  |   p |  -------- |    - q |  -------- |   |      with rc = cutshortrange 
  !         q - p     \     \   rc    /          \   rc    /    / 
  ! 
  ! ==================================================================================================
  

  ! ==================================================================================================
  !  truncation presented in J. Chem. Phys. 135 (2011) , Sengupta, Vasconcelos, Affouard, Sastry
  ! 
  !  ctrunc = 'quadratic'
  !  trunc  = 2    
  ! 
  !
  !           eps    /    / sigma* \ q         / sigma* \ p  \
  !  V  =   ------- |  p | ------- |    -  q  | --------|    |   +  c1 r^2  -  c2    with  sigma* = 2^(1/6)*sigma
  !          q - p   \    \   r   /            \    r   /    /
  !
  !
  ! Sage (January 2013) 
  !     
  !              eps p  q           /  / sigma* \ q       /  sigma* \ p \
  !    c1 =  --------------------- |  | --------|    -   | --------- |  |
  !          2  ( q - p ) * rc^2    \  \   rc   /         \   rc    /   /
  ! 
  !    and
  !     
  !           epsilon     /           / sigma* \ q               / sigma* \ p  \
  !    c2 =  ----------- |  (2p+qp)  | --------|     - (2q+pq)  | --------|   |
  !          2 ( q - p )  \           \   rc   /                 \   rc   /   /       
  !
  ! ==================================================================================================
  do it = 1 , ntype 
    do jt = 1 , ntype

          ! intermediate terms 
          rcut   ( it , jt ) = cutshortrange                               ! rc
          rcutsq ( it , jt ) = rcut ( it , jt ) * rcut   ( it , jt )       ! rc^2 
          rcut3  ( it , jt ) = rcut ( it , jt ) * rcutsq ( it , jt )       ! rc^3
          ppqq   ( it , jt ) = pp   ( it , jt ) * qq     ( it , jt )       ! p x q
          rskin  ( it , jt ) = rcut ( it , jt ) + skindiff

         if ( rskin ( it , jt ) .gt. rskinmax ) rskinmax = rskin ( it , jt )
           rskinsq ( it , jt ) = rskin ( it , jt ) * rskin ( it , jt )
           ! eps / q - p   
           epsp ( it , jt )= epslj( it , jt )/( qq ( it , jt )-pp ( it , jt ) )
           ! sigma*^2 
           sigsq ( it , jt )= two16 * two16 * sigmalj ( it , jt ) * sigmalj ( it , jt )
           ! sigma*^2 / rc ^2
           sr2 ( it , jt ) = sigsq ( it , jt )/ rcutsq ( it , jt )
           ! sigma* / rc 
           sr( it ,jt )    = SQRT ( sr2( it , jt )  )
           ! (sigma* / rc ) ^ p
           srp( it , jt )  = sr ( it , jt ) ** pp ( it , jt )
           ! (sigma* / rc ) ^ q 
           srq( it , jt )  = sr ( it , jt ) ** qq ( it , jt )
           ! trunc = 1
           uc ( it , jt )  = epsp ( it , jt ) * ( pp ( it , jt ) * srq( it , jt ) - qq ( it , jt ) * srp( it , jt ) )
           ! trunc = 2
           ! c1
           uc1 ( it , jt ) = epsp ( it , jt ) *  ppqq ( it , jt ) / ( 2.0_dp * rcutsq ( it , jt ) ) * ( srq( it , jt ) - srp( it , jt ) ) 
           ! c2
           uc2 ( it , jt ) = 0.5_dp * epsp( it , jt )  * (  &
                         ( 2.0_dp * pp ( it , jt ) + ppqq ( it , jt )  ) * srq( it , jt ) - &
                         ( 2.0_dp * qq ( it , jt ) + ppqq ( it , jt )  ) * srp( it , jt ) )
           ! for the virial
           fc ( it , jt ) =  ppqq ( it , jt ) * epsp ( it , jt ) /  sigsq ( it , jt ) 
           ! morse
           fm ( it , jt ) = - 2.0_dp * epsmor ( it , jt ) * rhomor ( it , jt ) * EXP ( rhomor ( it , jt ) * sigmamor ( it , jt ) )  
           rs ( it , jt ) = EXP ( rhomor ( it , jt ) * sigmamor( it , jt ) ) 
           ! tail energy
           ut ( it , jt ) = epsp ( it , jt ) * ( pp ( it , jt ) * srq ( it , jt ) / qq3 ( it , jt ) - &
                                                 qq ( it , jt ) * srp ( it , jt ) / pp3 ( it , jt )  )       
           pt ( it , jt ) = ppqq ( it , jt ) * epsp ( it , jt ) * ( srq ( it , jt ) / qq3 ( it , jt ) - &
                                                                    srp ( it , jt ) / pp3 ( it , jt )  )       

           ut ( it , jt ) = ut ( it , jt ) * rcut3 ( it , jt ) * tpi 
           pt ( it , jt ) = pt ( it , jt ) * rcut3 ( it , jt ) * tpi

           if ( ( natmi ( it ) .ne. 0 ) .and. ( natmi ( jt ) .ne. 0 ) ) &
           u_tail = u_tail + ut ( it , jt ) * natmi ( it ) * natmi ( jt ) / simu_cell%omega
           if ( ( natmi ( it ) .ne. 0 ) .and. ( natmi ( jt ) .ne. 0 ) ) &
           ptail = ptail + pt ( it , jt ) * natmi ( it ) * natmi ( jt ) / simu_cell%omega


!#ifdef debug
!  WRITE ( stdout , '(2i6,7e16.6)' ) it , jt , uc ( it , jt )  , epsp ( it , jt ) , pp ( it , jt ) , qq ( it , jt ) , srq( it , jt ) , srp( it , jt ) ,rcutsq ( it , jt ) 
!#endif
    enddo
  enddo
  ! V(rc) for the shift of the bmhft(d) potential (CHIK)
  ucut_bmhft = 0.0_dp
  if ( lsmooth_bmhft ) then
    do it = 1 , ntype
      do jt = 1 , ntype
        CALL bmhftd_pairs ( 1 , it , (/ jt /) , (/ cutshortrange * cutshortrange /) , ucut_bmhft ( it , jt ) , wcut , .false. )
      enddo
    enddo
  endif

           pvtail = ptail /simu_cell%omega / 3.0d0 ! virial 
           ptail = pvtail /press_unit ! virial to pressure
           io_node write(stdout,'(a,e16.6)') 'long range correction (init) energy   ',u_tail
           io_node write(stdout,'(a,e16.6)') 'long range correction (init) pvirial  ',pvtail
           io_node write(stdout,'(a,e16.6)') 'long range correction (init) pressure ',ptail
 
#ifdef debug_quadratic
  do it = 1 , ntype 
    WRITE ( stdout , '(a,<ntype>e16.6)' ) 'uc1 ',(uc1(it,jt),jt=1,ntype)
    WRITE ( stdout , '(a,<ntype>e16.6)' ) 'uc2 ',(uc2(it,jt),jt=1,ntype)
  enddo
#endif

  return

END SUBROUTINE initialize_param_non_bonded


! *********************** SUBROUTINE engforce_nmlj_pbc *************************
!
! total potential energy forces for each atoms for a nmlj potential with
! periodic boundaries conditions, with or without vnlist.
!
! author : F.Affouard / FMV
!
! note : adapted from F. Affouard code. Parallelized in december 2008
!
! ******************************************************************************
SUBROUTINE engforce_nmlj_pbc 

  USE constants,                ONLY :  press_unit
  USE config,                   ONLY :  natm , rx , ry , rz , fx , fy , fz, tau_nonb ,  &
                                        atype , itype , verlet_vdw , ntype , simu_cell , atom_dec
  USE control,                  ONLY :  lvnlist 
  USE thermodynamic,            ONLY :  u_lj , vir_lj , write_thermo
  USE time,                     ONLY :  forcetimetot 
  USE cell,                     ONLY :  kardir , dirkar

  implicit none

  ! local
  integer          :: ia , ja , it , jt , k , jb , ncand , npair , ierr 
  integer          :: p1 , p2
  integer       , dimension (:) , allocatable :: jl                   ! neighbours of ia
  real(kind=dp) , dimension (:) , allocatable :: xl , yl , zl , r2l   ! distance vectors and squares
  real(kind=dp) , dimension (:) , allocatable :: ul , wl              ! energy and force / r
  real(kind=dp) :: rxi , ryi , rzi
  real(kind=dp) :: sxij , syij , szij 
  real(kind=dp) :: sr2 , srp , srq , lsr
  real(kind=dp) :: fxij , fyij , fzij
  real(kind=dp) :: fxi , fyi , fzi
  real(kind=dp) :: txx , tyy , tzz , txy , txz , tyz
  real(kind=dp) :: ptwo ( ntype , ntype )
  real(kind=dp) :: qtwo ( ntype , ntype )
  real(kind=dp) :: ttt1 , ttt2 
  real(kind=dp) :: u , vir 

#ifdef debug_nmlj
  WRITE ( stdout , '(a,2i6)' ) 'debug : atom decomposition ',atom_dec%istart,atom_dec%iend
  do ia=1,natm
    WRITE ( stdout , '(a,i6,a,a)' )  'debug : atype ',ia,'',atype(ia)
    WRITE ( stdout , '(a,i6,a,i4)' ) 'debug : itype ',ia,'',itype(ia)
  enddo
#endif
#ifdef MPI
  ttt1 = MPI_WTIME(ierr) ! timing info
#endif
  cccc = cccc + 1

  u   = 0.0_dp
  vir = 0.0_dp
  fx  = 0.0_dp
  fy  = 0.0_dp
  fz  = 0.0_dp
  tau_nonb = 0.0d0
 
  do jt = 1 , ntype
    do it = 1 , ntype
      ptwo ( it , jt ) = plj ( it , jt ) * 0.5_dp
      qtwo ( it , jt ) = qlj ( it , jt ) * 0.5_dp
    enddo
  enddo

!  if ( lvnlist ) CALL vnlistcheck ( verlet_vdw )

  ! ======================================
  !         cartesian to direct 
  ! ======================================
  CALL kardir ( natm , rx , ry , rz , simu_cell%B )

  txx = 0.0_dp ; tyy = 0.0_dp ; tzz = 0.0_dp
  txy = 0.0_dp ; txz = 0.0_dp ; tyz = 0.0_dp

  allocate ( jl ( natm ) , xl ( natm ) , yl ( natm ) , zl ( natm ) , r2l ( natm ) , ul ( natm ) , wl ( natm ) )

  ! ==========================================================================
  !  for each atom ia, the work is divided in short loops without tests or 
  !  dependencies, that the compiler can vectorize :
  !   1) distances of all the candidates ( verlet list or all ja > ia )
  !   2) selection of the pairs inside the cutoff
  !   3) energy and force of each pair 
  !   4) sums on ia 
  !   5) reaction on the neighbours ja
  ! ==========================================================================
  do ia = atom_dec%istart , atom_dec%iend
    rxi = rx ( ia )
    ryi = ry ( ia )
    rzi = rz ( ia )
    p1  = itype ( ia )
    if ( lvnlist ) then
      ! verlet list : ja index in point arrays
      jb    = verlet_vdw%point( ia )
      ncand = verlet_vdw%point( ia + 1 ) - jb
      do k = 1 , ncand
        jl ( k ) = verlet_vdw%list ( jb + k - 1 )
      enddo
    else
      ! else all ja > ia
      ncand = natm - ia
      do k = 1 , ncand
        jl ( k ) = ia + k
      enddo
    endif

    ! 1) distances
    do k = 1 , ncand
      ja   = jl ( k )
      sxij = rxi - rx ( ja )
      syij = ryi - ry ( ja )
      szij = rzi - rz ( ja )
      sxij = sxij - ANINT ( sxij )
      syij = syij - ANINT ( syij )
      szij = szij - ANINT ( szij )
      xl  ( k ) = sxij * simu_cell%A(1,1) + syij * simu_cell%A(1,2) + szij * simu_cell%A(1,3)
      yl  ( k ) = sxij * simu_cell%A(2,1) + syij * simu_cell%A(2,2) + szij * simu_cell%A(2,3)
      zl  ( k ) = sxij * simu_cell%A(3,1) + syij * simu_cell%A(3,2) + szij * simu_cell%A(3,3)
      r2l ( k ) = xl ( k ) * xl ( k ) + yl ( k ) * yl ( k ) + zl ( k ) * zl ( k )
    enddo

    ! 2) pairs inside the cutoff
    npair = 0
    do k = 1 , ncand
      if ( r2l ( k ) .lt. rcutsq ( p1 , itype ( jl ( k ) ) ) ) then
        npair = npair + 1
        jl  ( npair ) = jl  ( k )
        xl  ( npair ) = xl  ( k )
        yl  ( npair ) = yl  ( k )
        zl  ( npair ) = zl  ( k )
        r2l ( npair ) = r2l ( k )
      endif
    enddo

    ! 3) potential energy and force 
    do k = 1 , npair
      p2  = itype ( jl ( k ) )
      sr2 = sigsq(p1,p2) / r2l ( k )
      lsr = LOG ( sr2 )                  ! one LOG and two EXP : faster than two powers
      srp = EXP ( ptwo(p1,p2) * lsr )    ! ( sigma* / r ) ^ p
      srq = EXP ( qtwo(p1,p2) * lsr )    ! ( sigma* / r ) ^ q
      ul ( k ) = epsp(p1,p2) * ( plj(p1,p2) * srq - qlj(p1,p2) * srp )
      wl ( k ) = fc(p1,p2) * ( srq - srp ) * sr2
    enddo
    ! truncation
    if ( trunc .eq. 1 ) then
      do k = 1 , npair
        ul ( k ) = ul ( k ) - uc ( p1 , itype ( jl ( k ) ) )
      enddo
    else if ( trunc .eq. 2 ) then
      do k = 1 , npair
        p2 = itype ( jl ( k ) )
        ul ( k ) = ul ( k ) + uc1(p1,p2) * r2l ( k ) - uc2(p1,p2)
      enddo
    endif

    ! 4) energy, virial, stress tensor (symmetric) and force on ia
    fxi = 0.0_dp
    fyi = 0.0_dp
    fzi = 0.0_dp
    do k = 1 , npair
      fxij = wl ( k ) * xl ( k )
      fyij = wl ( k ) * yl ( k )
      fzij = wl ( k ) * zl ( k )
      u    = u   + ul ( k )
      vir  = vir + wl ( k ) * r2l ( k )
      fxi  = fxi + fxij
      fyi  = fyi + fyij
      fzi  = fzi + fzij
      txx  = txx + xl ( k ) * fxij
      tyy  = tyy + yl ( k ) * fyij
      tzz  = tzz + zl ( k ) * fzij
      txy  = txy + xl ( k ) * fyij
      txz  = txz + xl ( k ) * fzij
      tyz  = tyz + yl ( k ) * fzij
    enddo
    fx ( ia ) = fx ( ia ) + fxi
    fy ( ia ) = fy ( ia ) + fyi
    fz ( ia ) = fz ( ia ) + fzi

    ! 5) forces on the neighbours
    do k = 1 , npair
      ja = jl ( k )
      fx ( ja ) = fx ( ja ) - wl ( k ) * xl ( k )
      fy ( ja ) = fy ( ja ) - wl ( k ) * yl ( k )
      fz ( ja ) = fz ( ja ) - wl ( k ) * zl ( k )
    enddo
  enddo

  deallocate ( jl , xl , yl , zl , r2l , ul , wl )

  tau_nonb(1,1) = txx ; tau_nonb(2,2) = tyy ; tau_nonb(3,3) = tzz
  tau_nonb(1,2) = txy ; tau_nonb(2,1) = txy
  tau_nonb(1,3) = txz ; tau_nonb(3,1) = txz
  tau_nonb(2,3) = tyz ; tau_nonb(3,2) = tyz
  tau_nonb = tau_nonb / simu_cell%omega / press_unit
  vir = vir/3.0_dp

#ifdef MPI
  ttt2 = MPI_WTIME(ierr) ! timing info
  forcetimetot = forcetimetot + ( ttt2 - ttt1 )
#endif

  CALL MPI_ALL_REDUCE_DOUBLE_SCALAR ( u   ) 
  CALL MPI_ALL_REDUCE_DOUBLE_SCALAR ( vir ) 
  
  CALL MPI_ALL_REDUCE_DOUBLE ( fx , natm ) 
  CALL MPI_ALL_REDUCE_DOUBLE ( fy , natm ) 
  CALL MPI_ALL_REDUCE_DOUBLE ( fz , natm ) 

  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb( 1, : ) , 3  )
  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb( 2, : ) , 3  )
  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb( 3, : ) , 3  )


  u_lj = u 
  vir_lj = vir
  
  ! ======================================
  !         direct to cartesian
  ! ======================================
  CALL dirkar ( natm , rx , ry , rz , simu_cell%A )

  return

END SUBROUTINE engforce_nmlj_pbc

! *********************** SUBROUTINE engforce_nmlj_nopbc ***********************
!
! total potential energy forces for each atoms for a nmlj potential with
! *NO* periodic boundaries conditions, with or without vnlist (lvnlist=.TRUE.OR.FALSE.)
!
! ******************************************************************************
SUBROUTINE engforce_nmlj_nopbc 

  USE constants,                ONLY :  press_unit
  USE config,                   ONLY :  natm , rx , ry , rz , fx , fy , fz , itype , ntype , tau_nonb , simu_cell , atom_dec , verlet_vdw
  USE control,                  ONLY :  lvnlist
  USE thermodynamic,            ONLY :  u_lj , vir_lj

  implicit none

  ! local
  integer :: ia , ja , it, jt, j1, je, jb !, ierr
  integer :: p1, p2
  real(kind=dp) :: rxi , ryi , rzi
  real(kind=dp) :: rxij , ryij , rzij , sr2 , rijsq , srp , srq
  real(kind=dp) :: wij , fxij , fyij , fzij
  real(kind=dp) :: ptwo ( ntype , ntype )
  real(kind=dp) :: qtwo ( ntype , ntype )
  real(kind=dp) :: u, vir

  u = 0.0_dp
  vir = 0.0_dp
  fx = 0.0_dp
  fy = 0.0_dp
  fz = 0.0_dp
  tau_nonb = 0.0_dp

  do jt = 1 , ntype
    do it = 1 , ntype
      ptwo ( it , jt ) = plj ( it , jt ) * 0.5_dp
      qtwo ( it , jt ) = qlj ( it , jt ) * 0.5_dp
    enddo
  enddo

!  if ( lvnlist ) CALL vnlistcheck ( verlet_vdw )
  do ia = atom_dec%istart, atom_dec%iend
    rxi = rx ( ia )
    ryi = ry ( ia )
    rzi = rz ( ia )
    if ( lvnlist ) then
      jb = verlet_vdw%point ( ia )
      je = verlet_vdw%point ( ia + 1 ) - 1
    else
      jb = ia 
      je = atom_dec%iend
    endif
    do j1 = jb, je
      if ( lvnlist ) then
        ja = verlet_vdw%list(j1)
      else
        ja = j1
      endif
      if ( ( lvnlist .and. ja .ne. ia ) .or. ( .not. lvnlist .and. ja .gt. ia )  ) then
        rxij = rxi - rx ( ja )
        ryij = ryi - ry ( ja )
        rzij = rzi - rz ( ja )
        rijsq = rxij * rxij + ryij * ryij + rzij * rzij
        p1 = itype ( ia )
        p2 = itype ( ja )
        if ( rijsq .lt. rcutsq(p1,p2) ) then
          sr2 = sigsq(p1,p2) / rijsq
          srp = sr2 ** (ptwo(p1,p2))
          srq = sr2 ** (qtwo(p1,p2))
          if ( trunc .eq. 1 ) then
            u =  u + epsp(p1,p2) * ( plj(p1,p2) * srq - qlj(p1,p2) * srp ) - uc(p1,p2)
          endif
          if ( trunc .eq. 2 ) then
            u =  u + epsp(p1,p2) * ( plj(p1,p2) * srq -qlj(p1,p2) * srp ) + uc1(p1,p2) * rijsq - uc2(p1,p2)
          endif
          wij = fc(p1,p2) * (srq-srp) * sr2
          vir = vir + wij * rijsq
          fxij = wij * rxij
          fyij = wij * ryij
          fzij = wij * rzij
          fx ( ia ) = fx ( ia ) + fxij
          fy ( ia ) = fy ( ia ) + fyij
          fz ( ia ) = fz ( ia ) + fzij
          fx ( ja ) = fx ( ja ) - fxij
          fy ( ja ) = fy ( ja ) - fyij
          fz ( ja ) = fz ( ja ) - fzij
          ! stress tensor
          tau_nonb(1,1) = tau_nonb(1,1) + rxij * fxij
          tau_nonb(1,2) = tau_nonb(1,2) + rxij * fyij
          tau_nonb(1,3) = tau_nonb(1,3) + rxij * fzij
          tau_nonb(2,1) = tau_nonb(2,1) + ryij * fxij
          tau_nonb(2,2) = tau_nonb(2,2) + ryij * fyij
          tau_nonb(2,3) = tau_nonb(2,3) + ryij * fzij
          tau_nonb(3,1) = tau_nonb(3,1) + rzij * fxij
          tau_nonb(3,2) = tau_nonb(3,2) + rzij * fyij
          tau_nonb(3,3) = tau_nonb(3,3) + rzij * fzij
        endif
      endif
    enddo
  enddo
  tau_nonb = tau_nonb / simu_cell%omega / press_unit
  vir = vir / 3.0_dp

  CALL MPI_ALL_REDUCE_DOUBLE_SCALAR ( u ) 
  CALL MPI_ALL_REDUCE_DOUBLE_SCALAR ( vir ) 
  
  CALL MPI_ALL_REDUCE_DOUBLE ( fx , natm )
  CALL MPI_ALL_REDUCE_DOUBLE ( fy , natm )
  CALL MPI_ALL_REDUCE_DOUBLE ( fz , natm )
  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb ( 1 , : )  , 3  )
  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb ( 2 , : )  , 3  )
  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb ( 3 , : )  , 3  )

  u_lj = u
  vir_lj = vir

  return

END SUBROUTINE engforce_nmlj_nopbc

! *********************** SUBROUTINE engforce_nmlj_pbc_noshift *****************
!
! same as engforce_nmlj_pbc but with no shift in the potential
!
! note : if ok it should be merged !
!
!
! ******************************************************************************
SUBROUTINE engforce_nmlj_pbc_noshift 

  USE config,                   ONLY :  natm , rx , ry , rz , fx , fy , fz , itype , verlet_vdw , ntype , simu_cell , atom_dec
  USE control,                  ONLY :  lvnlist 
  USE thermodynamic,            ONLY :  u_lj , vir_lj
  USE time,                     ONLY :  forcetimetot

  implicit none

  ! local
  integer       :: ia , ja , it , jt , j1 , je , jb , ierr
  integer       :: p1 , p2
  real(kind=dp) :: rxi , ryi, rzi
  real(kind=dp) :: rxij , ryij , rzij
  real(kind=dp) :: sxij , syij , szij
  real(kind=dp) :: sr2 , rijsq , srp , srq
  real(kind=dp) :: wij , fxij , fyij , fzij
  real(kind=dp) :: ptwo ( ntype , ntype )
  real(kind=dp) :: qtwo ( ntype , ntype )
  real(kind=dp) :: ttt1 , ttt2
  real(kind=dp) :: u , vir
 
#ifdef MPI 
  ttt1 = MPI_WTIME(ierr) ! timing info
#endif 
  
  u   = 0.0_dp
  vir = 0.0_dp
  fx  = 0.0_dp
  fy  = 0.0_dp
  fz  = 0.0_dp
  

  do jt = 1 , ntype
    do it = 1 , ntype
      ptwo ( it , jt ) = plj ( it , jt ) * 0.5_dp
      qtwo ( it , jt ) = qlj ( it , jt ) * 0.5_dp
    enddo
  enddo

!  if ( lvnlist ) CALL vnlistcheck ( verlet_vdw )
  do ia = atom_dec%istart , atom_dec%iend
    rxi = rx ( ia )
    ryi = ry ( ia )
    rzi = rz ( ia )
    if ( lvnlist ) then
      jb = verlet_vdw%point ( ia )
      je = verlet_vdw%point ( ia + 1 ) - 1
    else
      jb = ia 
      je = atom_dec%iend 
    endif
    do j1 = jb, je
      if ( lvnlist ) then
        ja = verlet_vdw%list ( j1 )
      else
        ja = j1
      endif 
      if ( ( lvnlist .and. ja .ne. ia ) .or. ( .not. lvnlist .and. ja .gt. ia )  ) then
        rxij  = rxi - rx ( ja )
        ryij  = ryi - ry ( ja )
        rzij  = rzi - rz ( ja )
        sxij = rxij - nint ( rxij )
        syij = ryij - nint ( ryij )
        szij = rzij - nint ( rzij )
        rxij = sxij * simu_cell%A(1,1) + syij * simu_cell%A(1,2) + szij * simu_cell%A(1,3)
        ryij = sxij * simu_cell%A(2,1) + syij * simu_cell%A(2,2) + szij * simu_cell%A(2,3)
        rzij = sxij * simu_cell%A(3,1) + syij * simu_cell%A(3,2) + szij * simu_cell%A(3,3)
        rijsq = rxij * rxij + ryij * ryij + rzij * rzij
        p1    = itype ( ia )
        p2    = itype ( ja )
        if ( rijsq .lt. rcutsq(p1,p2) ) then
          sr2 = sigsq(p1,p2) / rijsq
          srp = sr2 ** (ptwo(p1,p2))
          srq = sr2 ** (qtwo(p1,p2))
          u =  u + epsp(p1,p2) * ( plj(p1,p2) * srq - qlj(p1,p2) * srp ) 
          wij = fc(p1,p2) * (srq-srp) * sr2
          vir = vir + wij * rijsq
          fxij = wij * rxij
          fyij = wij * ryij
          fzij = wij * rzij
          fx ( ia ) = fx ( ia ) + fxij
          fy ( ia ) = fy ( ia ) + fyij
          fz ( ia ) = fz ( ia ) + fzij
          fx ( ja ) = fx ( ja ) - fxij
          fy ( ja ) = fy ( ja ) - fyij
          fz ( ja ) = fz ( ja ) - fzij
        endif
      endif
    enddo
  enddo
  vir = vir/3.0_dp

#ifdef MPI 
  ttt2 = MPI_WTIME(ierr) ! timing info
  forcetimetot = forcetimetot + ( ttt2 - ttt1 )
#endif

  CALL MPI_ALL_REDUCE_DOUBLE_SCALAR ( u )
  CALL MPI_ALL_REDUCE_DOUBLE_SCALAR ( vir )

  CALL MPI_ALL_REDUCE_DOUBLE ( fx , natm )
  CALL MPI_ALL_REDUCE_DOUBLE ( fy , natm )
  CALL MPI_ALL_REDUCE_DOUBLE ( fz , natm )

  u_lj = u
  vir_lj = vir

  return

END SUBROUTINE engforce_nmlj_pbc_noshift


! *********************** SUBROUTINE engforce_bmhftd_pbc *****************
!
! total potential energy forces for each atoms for the bmhft(d) potential with
! periodic boundaries conditions, with or without vnlist.
!
! For each atom ia, the work is divided in short loops that the compiler can
! vectorize : pair_distances, pair_cutoff, bmhftd_pairs and pair_sum.
!
! ******************************************************************************
SUBROUTINE engforce_bmhftd_pbc

  USE constants,                ONLY :  press_unit
  USE config,                   ONLY :  natm , rx , ry , rz , fx , fy , fz, tau_nonb ,  &
                                        itype , ntype , simu_cell , atom_dec
  USE control,                  ONLY :  lvnlist , cutshortrange
  USE thermodynamic,            ONLY :  u_bmhft , vir_bmhft
  USE cell,                     ONLY :  kardir , dirkar

  implicit none

  ! local
  integer       :: ia , it , ncand , npair
  integer       :: nimg , n1 , n2 , n3 , img , img0 , k0
  logical       :: lmultimage
  integer       , dimension (:)   , allocatable :: jc , jl                      ! candidates, neighbours of ia
  real(kind=dp) , dimension (:)   , allocatable :: xc , yc , zc                 ! distance vectors of the candidates
  real(kind=dp) , dimension (:)   , allocatable :: xl , yl , zl , r2l , ul , wl ! same for the neighbours, r^2, energy and force / r
  real(kind=dp) , dimension (:,:) , allocatable :: shift                        ! translations of the periodic images
  real(kind=dp) :: rc2 ( ntype , ntype )
  real(kind=dp) :: u , vir , wmin

  u   = 0.0_dp
  vir = 0.0_dp
  fx  = 0.0_dp
  fy  = 0.0_dp
  fz  = 0.0_dp
  tau_nonb = 0.0d0

  ! pairs of types without interaction : no neighbour
  rc2 = rcutsq ( 1:ntype , 1:ntype )
  WHERE ( Abmhftd ( 1:ntype , 1:ntype ) .eq. 0.0_dp ) rc2 = 0.0_dp

  ! ==========================================================================
  !  minimum image convention when the cut-off is lower than half the
  !  smallest perpendicular width of the cell, else explicit sum over the
  !  periodic images (small cells, e.g. CHIK with rc = 6.5 A and 24 atoms)
  ! ==========================================================================
  wmin = MIN ( simu_cell%WA , simu_cell%WB , simu_cell%WC )
  lmultimage = ( cutshortrange .gt. 0.5_dp * wmin )
  nimg = 0
  if ( lmultimage ) nimg = CEILING ( cutshortrange / wmin + 0.5_dp )
  allocate ( shift ( 3 , ( 2 * nimg + 1 )**3 ) )
  img  = 0
  img0 = 0
  do n1 = -nimg , nimg
    do n2 = -nimg , nimg
      do n3 = -nimg , nimg
        img = img + 1
        if ( n1 .eq. 0 .and. n2 .eq. 0 .and. n3 .eq. 0 ) img0 = img
        shift ( : , img ) = n1 * simu_cell%A(:,1) + n2 * simu_cell%A(:,2) + n3 * simu_cell%A(:,3)
      enddo
    enddo
  enddo

  ! ======================================
  !         cartesian to direct
  ! ======================================
  CALL kardir ( natm , rx , ry , rz , simu_cell%B )

  allocate ( jc ( natm ) , xc ( natm ) , yc ( natm ) , zc ( natm ) )
  allocate ( jl ( natm ) , xl ( natm ) , yl ( natm ) , zl ( natm ) , r2l ( natm ) , ul ( natm ) , wl ( natm ) )

  do ia = atom_dec%istart , atom_dec%iend
    it = itype ( ia )
    ! with the periodic images, the first candidate is ia itself
    CALL pair_distances ( ia , lvnlist .and. .not. lmultimage , lmultimage , ncand , jc , xc , yc , zc )
    do img = 1 , SIZE ( shift , 2 )
      k0 = 1
      if ( lmultimage .and. img .eq. img0 ) k0 = 2
      CALL pair_cutoff ( k0 , ncand , jc , xc , yc , zc , shift ( : , img ) , rc2 ( it , : ) , npair , jl , xl , yl , zl , r2l )
      if ( npair .eq. 0 ) cycle
      CALL bmhftd_pairs ( npair , it , itype ( jl ( 1:npair ) ) , r2l , ul , wl , lsmooth_bmhft )
      ! self images : each pair (n,-n) seen twice -> factor 1/2 (forces cancel)
      if ( jl ( 1 ) .eq. ia ) then
        ul ( 1 ) = 0.5_dp * ul ( 1 )
        wl ( 1 ) = 0.5_dp * wl ( 1 )
      endif
      CALL pair_sum ( ia , npair , jl , xl , yl , zl , r2l , ul , wl , u , vir , fx , fy , fz , tau_nonb )
    enddo
  enddo

  deallocate ( jc , xc , yc , zc , jl , xl , yl , zl , r2l , ul , wl , shift )

  vir = vir/3.0_dp
  tau_nonb = tau_nonb / simu_cell%omega / press_unit

  CALL MPI_ALL_REDUCE_DOUBLE_SCALAR ( u   )
  CALL MPI_ALL_REDUCE_DOUBLE_SCALAR ( vir )

  CALL MPI_ALL_REDUCE_DOUBLE ( fx , natm )
  CALL MPI_ALL_REDUCE_DOUBLE ( fy , natm )
  CALL MPI_ALL_REDUCE_DOUBLE ( fz , natm )

  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb( 1, : ) , 3  )
  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb( 2, : ) , 3  )
  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb( 3, : ) , 3  )

  ! ======================================
  !         direct to cartesian
  ! ======================================
  CALL dirkar ( natm , rx , ry , rz , simu_cell%A )

  u_bmhft = u
  vir_bmhft = vir

  return

END SUBROUTINE engforce_bmhftd_pbc

! *********************** SUBROUTINE bmhftd_pairs ******************************
! bmhft(d) energy u and force factor w = - (dV/dr) / r of n pairs, between an
! ion of type p1 and ions of types p2, at the square distances r2
! V = A exp(-B r) - f6 C / r^6 - f8 D / r^8 + D24 / r^24
! f6, f8 : Tang-Toennies damping functions, see tt_damp.f90 (1 without lbmhftd)
! with lsm : V_s = ( V(r) - V(rc) ) exp ( - gamma2 / ( r - rc )^2 )  (CHIK)
! ******************************************************************************
SUBROUTINE bmhftd_pairs ( n , p1 , p2 , r2 , u , w , lsm )

  USE control,                  ONLY :  lbmhftd , cutshortrange
  USE tt_damp,                  ONLY :  E_TT

  implicit none

  integer       :: n , p1 , p2 ( n )
  real(kind=dp) :: r2 ( n ) , u ( n ) , w ( n )
  logical       :: lsm

  ! local
  integer       :: k , jt
  real(kind=dp) :: d , ir , ir2 , ir6 , ir8 , ir24 , ir6d , ir8d , erh
  real(kind=dp) :: br , br6 , ebr , s6 , s8 , fdiff6 , fdiff8 , s , g , dgdr

  if ( lbmhftd ) then
    do k = 1 , n
      jt   = p2 ( k )
      d    = SQRT ( r2 ( k ) )
      ir   = 1.0_dp / d
      ir2  = 1.0_dp / r2 ( k )
      erh  = Abmhftd(p1,jt) * EXP ( - Bbmhftd(p1,jt) * d )
      ir6  = ir2 * ir2 * ir2
      ir8  = ir6 * ir2
      ir24 = ir8 * ir8 * ir8 * D24bmhft(p1,jt)
      ir6  = ir6 * Cbmhftd(p1,jt)
      ir8  = ir8 * Dbmhftd(p1,jt)
      ! damping : f = 1 - exp(-br) sum_l br^l / l!  up to l = 6 and l = 8
      br   = BDbmhftd(p1,jt) * d
      ebr  = EXP ( - br )
      br6  = br * br * br
      br6  = br6 * br6
      s6   = E_TT(0) + br * ( E_TT(1) + br * ( E_TT(2) + br * ( E_TT(3) + br * ( E_TT(4) + br * ( E_TT(5) + br * E_TT(6) ) ) ) ) )
      s8   = s6 + br6 * br * ( E_TT(7) + br * E_TT(8) )
      ir6d = ir6 * ( 1.0_dp - s6 * ebr )
      ir8d = ir8 * ( 1.0_dp - s8 * ebr )
      fdiff6 = E_TT(6) * br6           * ebr * BDbmhftd(p1,jt)
      fdiff8 = E_TT(8) * br6 * br * br * ebr * BDbmhftd(p1,jt)
      u ( k ) = erh - ir6d - ir8d + ir24
      w ( k ) = ( Bbmhftd(p1,jt) * erh + ir6 * fdiff6 + ir8 * fdiff8 &
                + ( 24.0_dp * ir24 - 6.0_dp * ir6d - 8.0_dp * ir8d ) * ir ) * ir
    enddo
  else
    do k = 1 , n
      jt   = p2 ( k )
      d    = SQRT ( r2 ( k ) )
      ir   = 1.0_dp / d
      ir2  = 1.0_dp / r2 ( k )
      erh  = Abmhftd(p1,jt) * EXP ( - Bbmhftd(p1,jt) * d )
      ir6  = ir2 * ir2 * ir2
      ir8  = ir6 * ir2
      ir24 = ir8 * ir8 * ir8 * D24bmhft(p1,jt)
      ir6  = ir6 * Cbmhftd(p1,jt)
      ir8  = ir8 * Dbmhftd(p1,jt)
      u ( k ) = erh - ir6 - ir8 + ir24
      w ( k ) = ( Bbmhftd(p1,jt) * erh + ( 24.0_dp * ir24 - 6.0_dp * ir6 - 8.0_dp * ir8 ) * ir ) * ir
    enddo
  endif

  if ( lsm ) then
    do k = 1 , n
      jt   = p2 ( k )
      d    = SQRT ( r2 ( k ) )
      s    = d - cutshortrange
      g    = EXP ( - gamma2_bmhft / ( s * s ) )
      dgdr = g * 2.0_dp * gamma2_bmhft / ( s * s * s )
      u ( k ) = u ( k ) - ucut_bmhft(p1,jt)
      w ( k ) = w ( k ) * g - u ( k ) * dgdr / d
      u ( k ) = u ( k ) * g
    enddo
  endif

  return

END SUBROUTINE bmhftd_pairs

! *********************** SUBROUTINE pair_distances ****************************
! distance vectors between ia and its candidate neighbours jc (minimum image) :
! verlet list ( lvn ), else all ja > ia, and also ja = ia with lself
! rx , ry , rz are in direct coordinates
! ******************************************************************************
SUBROUTINE pair_distances ( ia , lvn , lself , ncand , jc , xc , yc , zc )

  USE config,                   ONLY :  natm , rx , ry , rz , verlet_vdw , simu_cell

  implicit none

  integer       :: ia , ncand , jc ( natm )
  logical       :: lvn , lself
  real(kind=dp) :: xc ( natm ) , yc ( natm ) , zc ( natm )

  ! local
  integer       :: k , ja , jb
  real(kind=dp) :: rxi , ryi , rzi , sxij , syij , szij

  if ( lvn ) then
    jb    = verlet_vdw%point( ia )
    ncand = verlet_vdw%point( ia + 1 ) - jb
    do k = 1 , ncand
      jc ( k ) = verlet_vdw%list ( jb + k - 1 )
    enddo
  else
    jb = ia
    if ( lself ) jb = ia - 1
    ncand = natm - jb
    do k = 1 , ncand
      jc ( k ) = jb + k
    enddo
  endif

  rxi = rx ( ia )
  ryi = ry ( ia )
  rzi = rz ( ia )
  do k = 1 , ncand
    ja   = jc ( k )
    sxij = rxi - rx ( ja )
    syij = ryi - ry ( ja )
    szij = rzi - rz ( ja )
    sxij = sxij - ANINT ( sxij )
    syij = syij - ANINT ( syij )
    szij = szij - ANINT ( szij )
    xc ( k ) = sxij * simu_cell%A(1,1) + syij * simu_cell%A(1,2) + szij * simu_cell%A(1,3)
    yc ( k ) = sxij * simu_cell%A(2,1) + syij * simu_cell%A(2,2) + szij * simu_cell%A(2,3)
    zc ( k ) = sxij * simu_cell%A(3,1) + syij * simu_cell%A(3,2) + szij * simu_cell%A(3,3)
  enddo

  return

END SUBROUTINE pair_distances

! *********************** SUBROUTINE pair_cutoff *******************************
! neighbours jl inside the cutoff, among the candidates k0 to ncand translated
! by shift. rc2 : square cutoff for each type of neighbour
! ******************************************************************************
SUBROUTINE pair_cutoff ( k0 , ncand , jc , xc , yc , zc , shift , rc2 , npair , jl , xl , yl , zl , r2l )

  USE config,                   ONLY :  natm , ntype , itype

  implicit none

  integer       :: k0 , ncand , npair , jc ( natm ) , jl ( natm )
  real(kind=dp) :: xc ( natm ) , yc ( natm ) , zc ( natm ) , shift ( 3 ) , rc2 ( ntype )
  real(kind=dp) :: xl ( natm ) , yl ( natm ) , zl ( natm ) , r2l ( natm )

  ! local
  integer       :: k
  real(kind=dp) :: r2

  do k = k0 , ncand
    r2l ( k ) = ( xc ( k ) + shift ( 1 ) )**2 + ( yc ( k ) + shift ( 2 ) )**2 + ( zc ( k ) + shift ( 3 ) )**2
  enddo

  npair = 0
  do k = k0 , ncand
    r2 = r2l ( k )
    if ( r2 .lt. rc2 ( itype ( jc ( k ) ) ) ) then
      npair = npair + 1
      jl  ( npair ) = jc ( k )
      xl  ( npair ) = xc ( k ) + shift ( 1 )
      yl  ( npair ) = yc ( k ) + shift ( 2 )
      zl  ( npair ) = zc ( k ) + shift ( 3 )
      r2l ( npair ) = r2
    endif
  enddo

  return

END SUBROUTINE pair_cutoff

! *********************** SUBROUTINE pair_sum **********************************
! adds the npair neighbours of ia, of energy ul and force factor wl, to the
! energy, the virial, the forces and the (symmetric) stress tensor
! ******************************************************************************
SUBROUTINE pair_sum ( ia , npair , jl , xl , yl , zl , r2l , ul , wl , u , vir , fxs , fys , fzs , tau )

  USE config,                   ONLY :  natm

  implicit none

  integer       :: ia , npair , jl ( natm )
  real(kind=dp) :: xl ( natm ) , yl ( natm ) , zl ( natm ) , r2l ( natm ) , ul ( natm ) , wl ( natm )
  real(kind=dp) :: u , vir , fxs ( natm ) , fys ( natm ) , fzs ( natm ) , tau ( 3 , 3 )

  ! local
  integer       :: k , ja
  real(kind=dp) :: fxij , fyij , fzij , fxi , fyi , fzi , us , vs
  real(kind=dp) :: txx , tyy , tzz , txy , txz , tyz

  us  = 0.0_dp ; vs  = 0.0_dp
  fxi = 0.0_dp ; fyi = 0.0_dp ; fzi = 0.0_dp
  txx = 0.0_dp ; tyy = 0.0_dp ; tzz = 0.0_dp
  txy = 0.0_dp ; txz = 0.0_dp ; tyz = 0.0_dp
  do k = 1 , npair
    fxij = wl ( k ) * xl ( k )
    fyij = wl ( k ) * yl ( k )
    fzij = wl ( k ) * zl ( k )
    us   = us  + ul ( k )
    vs   = vs  + wl ( k ) * r2l ( k )
    fxi  = fxi + fxij
    fyi  = fyi + fyij
    fzi  = fzi + fzij
    txx  = txx + xl ( k ) * fxij
    tyy  = tyy + yl ( k ) * fyij
    tzz  = tzz + zl ( k ) * fzij
    txy  = txy + xl ( k ) * fyij
    txz  = txz + xl ( k ) * fzij
    tyz  = tyz + yl ( k ) * fzij
  enddo
  u   = u   + us
  vir = vir + vs
  fxs ( ia ) = fxs ( ia ) + fxi
  fys ( ia ) = fys ( ia ) + fyi
  fzs ( ia ) = fzs ( ia ) + fzi
  tau(1,1) = tau(1,1) + txx
  tau(2,2) = tau(2,2) + tyy
  tau(3,3) = tau(3,3) + tzz
  tau(1,2) = tau(1,2) + txy
  tau(2,1) = tau(2,1) + txy
  tau(1,3) = tau(1,3) + txz
  tau(3,1) = tau(3,1) + txz
  tau(2,3) = tau(2,3) + tyz
  tau(3,2) = tau(3,2) + tyz

  ! forces on the neighbours
  do k = 1 , npair
    ja = jl ( k )
    fxs ( ja ) = fxs ( ja ) - wl ( k ) * xl ( k )
    fys ( ja ) = fys ( ja ) - wl ( k ) * yl ( k )
    fzs ( ja ) = fzs ( ja ) - wl ( k ) * zl ( k )
  enddo

  return

END SUBROUTINE pair_sum

! *********************** SUBROUTINE engforce_morse_pbc ************************
!
! total potential energy forces for each atoms for a morse potential with
! periodic boundaries conditions, with or without vnlist
! (lvnlist=.TRUE.OR.FALSE.)
!
!   V(r) = eps [ exp ( -2 rho ( r - sigma ) ) - 2 exp ( - rho ( r - sigma ) ) ]
!
! (eps : well depth, sigma : position of the minimum, rho in A^-1), cut at
! cutshortrange without shift. The forces are added to the ones of the other
! non-bonded potentials (lnmlj, lbmhft(d)) when they are also used.
!
! ******************************************************************************
SUBROUTINE engforce_morse_pbc 

  USE constants,                ONLY :  press_unit
  USE config,                   ONLY :  natm , rx , ry , rz , fx , fy , fz, itype , ntype , &
                                        simu_cell , atom_dec , tau_nonb
  USE control,                  ONLY :  lvnlist , lnmlj , lbmhft , lbmhftd
  USE thermodynamic,            ONLY :  u_morse , vir_morse
  USE time,                     ONLY :  forcetimetot
  USE cell,                     ONLY :  kardir , dirkar

  implicit none

  ! local
  integer          :: ia , k , ncand , npair , ierr
  integer          :: p1 , p2
  integer       , dimension (:) , allocatable :: jc , jl                      ! candidates, neighbours of ia
  real(kind=dp) , dimension (:) , allocatable :: xc , yc , zc                 ! distance vectors of the candidates
  real(kind=dp) , dimension (:) , allocatable :: xl , yl , zl , r2l , ul , wl ! same for the neighbours, r^2, energy and force / r
  real(kind=dp) :: rc2 ( ntype , ntype ) , noshift ( 3 )
  real(kind=dp) :: d , e1
  real(kind=dp) :: ttt1 , ttt2 
  real(kind=dp) :: u , vir
  real(kind=dp), dimension(:), allocatable :: fxm , fym , fzm

#ifdef MPI
  ttt1 = MPI_WTIME(ierr) ! timing info
#endif

  allocate ( fxm ( natm ) , fym ( natm ) , fzm ( natm ) )
  u   = 0.0_dp
  vir = 0.0_dp
  fxm = 0.0_dp
  fym = 0.0_dp
  fzm = 0.0_dp
  tau_nonb = 0.0_dp

  ! pairs of types without interaction : no neighbour
  noshift = 0.0_dp
  rc2 = rcutsq ( 1:ntype , 1:ntype )
  WHERE ( epsmor ( 1:ntype , 1:ntype ) .eq. 0.0_dp ) rc2 = 0.0_dp

  ! ======================================
  !         cartesian to direct 
  ! ======================================
  CALL kardir ( natm , rx , ry , rz , simu_cell%B )

  allocate ( jc ( natm ) , xc ( natm ) , yc ( natm ) , zc ( natm ) )
  allocate ( jl ( natm ) , xl ( natm ) , yl ( natm ) , zl ( natm ) , r2l ( natm ) , ul ( natm ) , wl ( natm ) )

  ! short loops that the compiler can vectorize, as in engforce_bmhftd_pbc
  do ia = atom_dec%istart , atom_dec%iend
    p1 = itype ( ia )
    CALL pair_distances ( ia , lvnlist , .false. , ncand , jc , xc , yc , zc )
    CALL pair_cutoff ( 1 , ncand , jc , xc , yc , zc , noshift , rc2 ( p1 , : ) , npair , jl , xl , yl , zl , r2l )
    do k = 1 , npair
      p2 = itype ( jl ( k ) )
      d  = SQRT ( r2l ( k ) )
      ! e1 = exp ( - rho ( r - sigma ) )
      e1 = EXP ( - rhomor(p1,p2) * ( d - sigmamor(p1,p2) ) )
      ul ( k ) = epsmor(p1,p2) * e1 * ( e1 - 2.0_dp )
      ! - dV/dr / r
      wl ( k ) = 2.0_dp * epsmor(p1,p2) * rhomor(p1,p2) * e1 * ( e1 - 1.0_dp ) / d
    enddo
    CALL pair_sum ( ia , npair , jl , xl , yl , zl , r2l , ul , wl , u , vir , fxm , fym , fzm , tau_nonb )
  enddo

  deallocate ( jc , xc , yc , zc , jl , xl , yl , zl , r2l , ul , wl )

  vir = vir/3.0_dp
  tau_nonb = tau_nonb / simu_cell%omega / press_unit

#ifdef MPI
  ttt2 = MPI_WTIME(ierr) ! timing info
  forcetimetot = forcetimetot+(ttt2-ttt1)
#endif

  CALL MPI_ALL_REDUCE_DOUBLE_SCALAR ( u   )
  CALL MPI_ALL_REDUCE_DOUBLE_SCALAR ( vir )

  CALL MPI_ALL_REDUCE_DOUBLE ( fxm , natm )
  CALL MPI_ALL_REDUCE_DOUBLE ( fym , natm )
  CALL MPI_ALL_REDUCE_DOUBLE ( fzm , natm )

  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb( 1, : ) , 3  )
  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb( 2, : ) , 3  )
  CALL MPI_ALL_REDUCE_DOUBLE ( tau_nonb( 3, : ) , 3  )

  ! the other non-bonded potentials (called before) set the forces
  if ( .not. ( lnmlj .or. lbmhft .or. lbmhftd ) ) then
    fx = 0.0_dp
    fy = 0.0_dp
    fz = 0.0_dp
  endif
  fx = fx + fxm
  fy = fy + fym
  fz = fz + fzm
  deallocate ( fxm , fym , fzm )

  u_morse = u
  vir_morse = vir

  ! ======================================
  !         direct to cartesian
  ! ======================================
  CALL dirkar ( natm , rx , ry , rz , simu_cell%A )

  return

END SUBROUTINE engforce_morse_pbc

END MODULE non_bonded 
! ===== fmV =====

