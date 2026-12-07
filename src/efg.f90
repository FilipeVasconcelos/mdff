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
! along with this program; if not, write to the Free Software
! Foundation, Inc., 51 Franklin Street, Fifth Floor, Boston, MA  02110-1301, USA.
! ===== fmV =====

! ======= Hardware =======
#include "symbol.h"
! ======= Hardware =======

! *********************** MODULE efg *******************************************
!> \brief
!! calc = 'efg' : electric field gradient (EFG) of given configurations
!!
!! the configurations are read in TRAJFF (ncefg configurations, format given
!! by itraj_format / trajff_data of controltag). For each configuration the
!! EFG tensor at all ions is computed with the electrostatics of the
!! coulombtag / pimtag sections (charges, dipoles, induced dipoles, ewald or
!! direct sum).
!!
!! output files (same conventions as calc = 'md' with lwrite_efg) :
!!  - EFGALL  : EFG tensor at each ion ( vxx vyy vzz vxy vxz vyz ), one block
!!              per configuration (header as TRAJFF)
!!  - NMRFF   : principal components |vxx| <= |vyy| <= |vzz| and asymmetry
!!              eta = ( vxx - vyy ) / vzz, one block per configuration
!!  - DTVZZFF : distribution of vzz per type          ( if lefg_stat )
!!  - DTETAFF : distribution of eta per type          ( if lefg_stat )
!!  - DTIBUFF : distribution of the five U_i per type ( if lefg_stat )
!!              ( Czjzek et al. PRB 23, 2513 (1981) )
!!
!! lefg_restart = .true. : the EFG are not computed but read in EFGALL
!! ( ASCII, as written by a previous calc = 'efg' ) to redo the analysis.
!! The sign convention of NMRFF is given by lefg_vasp_sign ( fieldtag ).
! ******************************************************************************
MODULE efg

  USE constants,                ONLY :  dp
  USE io,                       ONLY :  stdin , stdout , ionode , ioprint , ioprintnode
  USE mpimdff

  implicit none

  integer       :: ncefg          !< number of configurations read in TRAJFF ( or EFGALL )
  logical       :: lefg_restart   !< read the EFG in EFGALL instead of computing them
  logical       :: lefg_stat      !< distributions of vzz , eta and U_i
  real(kind=dp) :: vzzmin         !< lower bound of the vzz distribution ( upper bound = - vzzmin )
  real(kind=dp) :: umin           !< lower bound of the U_i distributions ( upper bound = - umin )
  real(kind=dp) :: reseta         !< resolution of the eta distribution
  real(kind=dp) :: resvzz         !< resolution of the vzz distribution
  real(kind=dp) :: resu           !< resolution of the U_i distributions
  real(kind=dp) :: smax           !< not used ( kept for old control files )

  integer :: nbins_eta , nbins_vzz , nbins_u

  ! distributions ( type , bin ) , type 0 = all ions
  real(kind=dp), dimension ( : , : )     , allocatable :: dvzz , deta
  real(kind=dp), dimension ( : , : , : ) , allocatable :: du

CONTAINS

! *********************** SUBROUTINE efg_default_tag ***************************
SUBROUTINE efg_default_tag

  implicit none

  ncefg        = 1
  lefg_restart = .false.
  lefg_stat    = .false.
  vzzmin       = -4.0_dp
  umin         = -2.0_dp
  reseta       = 0.01_dp
  resvzz       = 0.01_dp
  resu         = 0.01_dp
  smax         = 0.0_dp

  return

END SUBROUTINE efg_default_tag

! *********************** SUBROUTINE efg_check_tag *****************************
SUBROUTINE efg_check_tag

  implicit none

  if ( ncefg .lt. 1 ) then
    io_node WRITE ( stdout , '(a)' ) 'ERROR efgtag : ncefg must be >= 1'
    STOP
  endif
  if ( lefg_stat .and. ( vzzmin .ge. 0.0_dp .or. umin .ge. 0.0_dp ) ) then
    io_node WRITE ( stdout , '(a)' ) 'ERROR efgtag : vzzmin and umin must be < 0'
    STOP
  endif
  if ( lefg_stat .and. ( reseta .le. 0.0_dp .or. resvzz .le. 0.0_dp .or. resu .le. 0.0_dp ) ) then
    io_node WRITE ( stdout , '(a)' ) 'ERROR efgtag : reseta, resvzz and resu must be > 0'
    STOP
  endif

  nbins_eta = NINT ( 1.0_dp / reseta )
  nbins_vzz = NINT ( - 2.0_dp * vzzmin / resvzz )
  nbins_u   = NINT ( - 2.0_dp * umin   / resu   )

  return

END SUBROUTINE efg_check_tag

! *********************** SUBROUTINE efg_init **********************************
!> \brief
!! read efgtag namelist
! ******************************************************************************
SUBROUTINE efg_init

  implicit none

  character(len=132) :: filename
  integer            :: ioerr

  namelist /efgtag/  ncefg        , &
                     lefg_restart , &
                     lefg_stat    , &
                     vzzmin       , &
                     umin         , &
                     reseta       , &
                     resvzz       , &
                     resu         , &
                     smax

  CALL efg_default_tag

  CALL getarg (1,filename)
  OPEN ( stdin , file = filename)
  READ ( stdin , efgtag , iostat=ioerr )
  if ( ioerr .lt. 0 )  then
    io_node WRITE ( stdout, '(a)') 'ERROR reading input_file : efgtag section is absent'
    STOP
  elseif ( ioerr .gt. 0 )  then
    io_node WRITE ( stdout, '(a,i8)') 'ERROR reading input_file : efgtag wrong tag',ioerr
    STOP
  endif
  CLOSE ( stdin )

  CALL efg_check_tag

  return

END SUBROUTINE efg_init

! *********************** SUBROUTINE efg_print_info ****************************
SUBROUTINE efg_print_info ( kunit )

  implicit none

  integer, intent(in) :: kunit

  if ( ionode ) then
    WRITE ( kunit , '(a)' )        'electric field gradient of given configurations ( calc = efg )'
    if ( lefg_restart ) then
      WRITE ( kunit , '(a)' )      'EFG read from file                   :   EFGALL'
    else
      WRITE ( kunit , '(a)' )      'configurations read from file        :   TRAJFF'
    endif
    WRITE ( kunit , '(a,i8)' )     'number of configurations ncefg       = ',ncefg
    WRITE ( kunit , '(a,l2)' )     'distributions ( lefg_stat )          = ',lefg_stat
    if ( lefg_stat ) then
      WRITE ( kunit , '(a,2f10.4)' ) 'vzz range , resolution               = ',vzzmin , resvzz
      WRITE ( kunit , '(a,f10.4)' )  'eta resolution                       = ',reseta
      WRITE ( kunit , '(a,2f10.4)' ) 'U_i range , resolution               = ',umin , resu
    endif
    WRITE ( kunit , '(a)' )        'output : EFGALL , NMRFF'
    if ( lefg_stat ) WRITE ( kunit , '(a)' ) '         DTVZZFF , DTETAFF , DTIBUFF'
    blankline(kunit)
  endif

  return

END SUBROUTINE efg_print_info

! *********************** SUBROUTINE efgcalc ***********************************
!> \brief
!! main driver of calc = 'efg'
! ******************************************************************************
SUBROUTINE efgcalc

  USE control,          ONLY :  myrank , numprocs , lcoulomb , longrange , itraj_format , trajff_data , &
                                cutlongrange , cutshortrange , lvnlist
  USE config,           ONLY :  natm , ntype , rhoN , config_alloc , simu_cell , atom_dec , &
                                read_traj , read_traj_header , verlet_coul , verlet_vdw
  USE io,               ONLY :  kunit_TRAJFF , kunit_EFGALL , kunit_NMRFF
  USE cell,             ONLY :  lattice
  USE field,            ONLY :  field_init
  USE coulomb,          ONLY :  doefg , km_coul , alphaES , efg_t
  USE kspace,           ONLY :  kpoint_sum_init
  USE engforce_driver,  ONLY :  engforce

  implicit none

  integer :: ic

  if ( .not. lefg_restart .and. .not. lcoulomb ) then
    io_node WRITE ( stdout , '(a)' ) 'ERROR calc = efg needs lcoulomb = .true. ( or lefg_restart = .true. )'
    STOP
  endif

  ! ======================================
  !  first configuration : natm , ntype ..
  ! ======================================
  if ( lefg_restart ) then
    OPEN ( UNIT = kunit_EFGALL , FILE = 'EFGALL' , STATUS = 'OLD' )
    CALL read_efgall_header ( kunit_EFGALL )
    REWIND ( kunit_EFGALL )
  else
    if ( itraj_format .ne. 0 ) OPEN ( UNIT = kunit_TRAJFF , FILE = 'TRAJFF' )
    if ( itraj_format .eq. 0 ) OPEN ( UNIT = kunit_TRAJFF , FILE = 'TRAJFF' , form = 'unformatted')
    CALL read_traj_header ( kunit_TRAJFF , itraj_format )
    if ( itraj_format .ne. 0 ) OPEN ( UNIT = kunit_TRAJFF , FILE = 'TRAJFF' )
    if ( itraj_format .eq. 0 ) OPEN ( UNIT = kunit_TRAJFF , FILE = 'TRAJFF' , form = 'unformatted')
  endif

  CALL lattice ( simu_cell )
  rhoN = REAL ( natm , kind = dp ) / simu_cell%omega

  CALL print_general_info( stdout )
  CALL efg_print_info( stdout )

  CALL config_alloc
  CALL do_split ( natm , myrank , numprocs , atom_dec , 'atoms' )
  ! fieldtag ( charges ... and lefg_vasp_sign ) is also needed with lefg_restart
  CALL field_init
  if ( .not. lefg_restart ) then
    if ( longrange .eq. 'ewald' ) CALL do_split ( km_coul%nk , myrank , numprocs , km_coul%kpt_dec , 'k-pts' )
    doefg = .true.
  endif

  if ( .not. allocated ( efg_t ) ) allocate ( efg_t ( 3 , 3 , natm ) )
  if ( lefg_stat ) CALL efg_stat_alloc ( ntype )

  if ( .not. lefg_restart ) then
    io_node OPEN ( UNIT = kunit_EFGALL , FILE = 'EFGALL' )
  endif
  io_node OPEN ( UNIT = kunit_NMRFF  , FILE = 'NMRFF' )

  conf : do ic = 1 , ncefg

    if ( lefg_restart ) then
      CALL read_efgall_conf ( kunit_EFGALL )
      CALL lattice ( simu_cell )
    else
      CALL read_traj ( kunit_TRAJFF , itraj_format , trajff_data )
      CALL lattice ( simu_cell )
      rhoN = REAL ( natm , kind = dp ) / simu_cell%omega
      CALL typeinfo_init
      ! k-points follow the cell of each configuration
      if ( longrange .eq. 'ewald' ) CALL kpoint_sum_init ( km_coul , alphaES )
      verlet_vdw%listname  = 'vdw'
      verlet_vdw%cut       = cutshortrange
      verlet_coul%listname = 'coul'
      verlet_coul%cut      = cutlongrange
      if ( lvnlist ) CALL vnlist_pbc
      ! keep the output of engforce for the first configuration only
      ioprint = ( ic .eq. 1 )
      if ( ionode ) ioprintnode = ioprint
      CALL engforce
      ioprint = .true.
      if ( ionode ) ioprintnode = .true.
      CALL write_efgall_conf ( kunit_EFGALL )
    endif
    io_node WRITE ( stdout , '(a,i8,a,i8,a)' ) 'config : [ ',ic,' / ',ncefg,' ]'

    CALL nmr_conf ( kunit_NMRFF , ic )

  enddo conf

  if ( lefg_restart ) then
    CLOSE ( kunit_EFGALL )
  else
    io_node CLOSE ( kunit_EFGALL )
    CLOSE ( kunit_TRAJFF )
  endif
  io_node CLOSE ( kunit_NMRFF  )

  if ( lefg_stat ) then
    CALL efg_stat_write
    CALL efg_stat_dealloc
  endif

  return

END SUBROUTINE efgcalc

! *********************** SUBROUTINE write_efgall_conf *************************
!> \brief
!! append the EFG of the current configuration to EFGALL ( same block as
!! write_EFGALL for calc = 'md' : TRAJFF-like header + one line per ion )
! ******************************************************************************
SUBROUTINE write_efgall_conf ( kunit )

  USE config,           ONLY :  system , natm , ntype , atype , simu_cell , atypei , natmi
  USE coulomb,          ONLY :  efg_t

  implicit none

  integer, intent(in) :: kunit
  integer :: ia , it

  if ( .not. ionode ) return

  WRITE ( kunit , * )  natm
  WRITE ( kunit , * )  system
  WRITE ( kunit , * )  simu_cell%A(1,1) , simu_cell%A(2,1) , simu_cell%A(3,1)
  WRITE ( kunit , * )  simu_cell%A(1,2) , simu_cell%A(2,2) , simu_cell%A(3,2)
  WRITE ( kunit , * )  simu_cell%A(1,3) , simu_cell%A(2,3) , simu_cell%A(3,3)
  WRITE ( kunit , * )  ntype
  WRITE ( kunit , * )  ( atypei ( it ) , it = 1 , ntype )
  WRITE ( kunit , * )  ( natmi  ( it ) , it = 1 , ntype )
  WRITE ( kunit ,'(a)') &
  '      ia type                   vxx                     vyy                     vzz                     vxy                     vxz                     vyz'
  do ia = 1 , natm
    WRITE ( kunit ,'(i8,2x,a3,6e24.16)') ia , atype ( ia ) , efg_t ( 1 , 1 , ia ) , efg_t ( 2 , 2 , ia ) , &
                                                             efg_t ( 3 , 3 , ia ) , efg_t ( 1 , 2 , ia ) , &
                                                             efg_t ( 1 , 3 , ia ) , efg_t ( 2 , 3 , ia )
  enddo

  return

END SUBROUTINE write_efgall_conf

! *********************** SUBROUTINE read_efgall_header ************************
!> \brief
!! natm , ntype , types of the first block of EFGALL ( lefg_restart )
! ******************************************************************************
SUBROUTINE read_efgall_header ( kunit )

  USE config,           ONLY :  system , natm , ntype , simu_cell , atypei , natmi

  implicit none

  integer, intent(in) :: kunit
  integer :: it

  READ ( kunit , * ) natm
  READ ( kunit , * ) system
  READ ( kunit , * ) simu_cell%A ( 1 , 1 ) , simu_cell%A ( 2 , 1 ) , simu_cell%A ( 3 , 1 )
  READ ( kunit , * ) simu_cell%A ( 1 , 2 ) , simu_cell%A ( 2 , 2 ) , simu_cell%A ( 3 , 2 )
  READ ( kunit , * ) simu_cell%A ( 1 , 3 ) , simu_cell%A ( 2 , 3 ) , simu_cell%A ( 3 , 3 )
  READ ( kunit , * ) ntype
  READ ( kunit , * ) ( atypei ( it ) , it = 1 , ntype )
  READ ( kunit , * ) ( natmi  ( it ) , it = 1 , ntype )

  return

END SUBROUTINE read_efgall_header

! *********************** SUBROUTINE read_efgall_conf **************************
!> \brief
!! read one block of EFGALL into efg_t ( lefg_restart )
! ******************************************************************************
SUBROUTINE read_efgall_conf ( kunit )

  USE config,           ONLY :  natm , atype , itype , ntype , atypei
  USE coulomb,          ONLY :  efg_t

  implicit none

  integer, intent(in) :: kunit
  integer :: ia , ja , it
  real(kind=dp) :: v ( 6 )

  CALL read_efgall_header ( kunit )
  READ ( kunit , * ) ! column labels
  do ia = 1 , natm
    READ ( kunit , * ) ja , atype ( ia ) , v
    efg_t ( 1 , 1 , ia ) = v ( 1 )
    efg_t ( 2 , 2 , ia ) = v ( 2 )
    efg_t ( 3 , 3 , ia ) = v ( 3 )
    efg_t ( 1 , 2 , ia ) = v ( 4 ) ; efg_t ( 2 , 1 , ia ) = v ( 4 )
    efg_t ( 1 , 3 , ia ) = v ( 5 ) ; efg_t ( 3 , 1 , ia ) = v ( 5 )
    efg_t ( 2 , 3 , ia ) = v ( 6 ) ; efg_t ( 3 , 2 , ia ) = v ( 6 )
    itype ( ia ) = 0
    do it = 1 , ntype
      if ( atype ( ia ) .eq. atypei ( it ) ) itype ( ia ) = it
    enddo
  enddo

  return

END SUBROUTINE read_efgall_conf

! *********************** SUBROUTINE efg_principal *****************************
!> \brief
!! eigenvalues of a symmetric EFG tensor sorted as |w1| <= |w2| <= |w3|
!! and asymmetry eta = ( w1 - w2 ) / w3
! ******************************************************************************
SUBROUTINE efg_principal ( t , w , eta )

  implicit none

  real(kind=dp), intent(in)  :: t ( 3 , 3 )
  real(kind=dp), intent(out) :: w ( 3 ) , eta
  integer, parameter :: lwork = 102
  real(kind=dp) :: v ( 3 , 3 ) , work ( lwork ) , tmp
  integer :: i , j , imin , ierr

  v = t
  CALL DSYEV ( 'N' , 'U' , 3 , v , 3 , w , work , lwork , ierr )
  if ( ierr .ne. 0 ) then
    WRITE ( stdout , '(a,i6)' ) 'ERROR call to DSYEV failed in efg_principal',ierr
    STOP
  endif
  do i = 1 , 2
    imin = i
    do j = i + 1 , 3
      if ( abs ( w ( j ) ) .lt. abs ( w ( imin ) ) ) imin = j
    enddo
    tmp = w ( i ) ; w ( i ) = w ( imin ) ; w ( imin ) = tmp
  enddo
  eta = 0.0_dp
  if ( w ( 3 ) .ne. 0.0_dp ) eta = ( w ( 1 ) - w ( 2 ) ) / w ( 3 )

  return

END SUBROUTINE efg_principal

! *********************** SUBROUTINE nmr_conf **********************************
!> \brief
!! NMRFF block of the current configuration and accumulation of the
!! distributions
! ******************************************************************************
SUBROUTINE nmr_conf ( kunit , ic )

  USE config,           ONLY :  natm , atype , itype
  USE coulomb,          ONLY :  efg_t
  USE field,            ONLY :  lefg_vasp_sign

  implicit none

  integer, intent(in) :: kunit , ic
  integer :: ia , it
  real(kind=dp) :: t ( 3 , 3 ) , w ( 3 ) , eta , sgn , u ( 5 )

  sgn = 1.0_dp
  if ( lefg_vasp_sign ) sgn = -1.0_dp

  if ( ionode ) then
    WRITE ( kunit , '(a,i8)' ) '# config ',ic
    WRITE ( kunit , '(a)' ) '#     ia type              vxx              vyy              vzz              eta'
  endif
  do ia = 1 , natm
    t = sgn * efg_t ( : , : , ia )
    CALL efg_principal ( t , w , eta )
    io_node WRITE ( kunit , '(i8,2x,a3,4f17.8)' ) ia , atype ( ia ) , w ( 1 ) , w ( 2 ) , w ( 3 ) , eta
    if ( lefg_stat ) then
      ! Czjzek components ( fixed frame )
      u ( 1 ) = 0.5_dp * t ( 3 , 3 )
      u ( 2 ) = t ( 1 , 3 ) / SQRT ( 3.0_dp )
      u ( 3 ) = t ( 2 , 3 ) / SQRT ( 3.0_dp )
      u ( 4 ) = t ( 1 , 2 ) / SQRT ( 3.0_dp )
      u ( 5 ) = ( t ( 1 , 1 ) - t ( 2 , 2 ) ) / ( 2.0_dp * SQRT ( 3.0_dp ) )
      it = itype ( ia )
      CALL efg_stat_add ( 0  , w ( 3 ) , eta , u )
      if ( it .gt. 0 ) CALL efg_stat_add ( it , w ( 3 ) , eta , u )
    endif
  enddo

  return

END SUBROUTINE nmr_conf

! *********************** SUBROUTINE efg_stat_alloc ****************************
SUBROUTINE efg_stat_alloc ( ntype )

  implicit none

  integer, intent(in) :: ntype

  allocate ( dvzz ( 0 : ntype , 0 : nbins_vzz - 1 ) )
  allocate ( deta ( 0 : ntype , 0 : nbins_eta - 1 ) )
  allocate ( du   ( 0 : ntype , 5 , 0 : nbins_u - 1 ) )
  dvzz = 0.0_dp
  deta = 0.0_dp
  du   = 0.0_dp

  return

END SUBROUTINE efg_stat_alloc

! *********************** SUBROUTINE efg_stat_dealloc **************************
SUBROUTINE efg_stat_dealloc

  implicit none

  deallocate ( dvzz , deta , du )

  return

END SUBROUTINE efg_stat_dealloc

! *********************** SUBROUTINE efg_stat_add ******************************
SUBROUTINE efg_stat_add ( it , vzz , eta , u )

  implicit none

  integer,       intent(in) :: it
  real(kind=dp), intent(in) :: vzz , eta , u ( 5 )
  integer :: k , i

  k = INT ( ( vzz - vzzmin ) / resvzz )
  if ( k .ge. 0 .and. k .lt. nbins_vzz ) dvzz ( it , k ) = dvzz ( it , k ) + 1.0_dp
  k = INT ( eta / reseta )
  if ( k .eq. nbins_eta ) k = nbins_eta - 1   ! eta = 1
  if ( k .ge. 0 .and. k .lt. nbins_eta ) deta ( it , k ) = deta ( it , k ) + 1.0_dp
  do i = 1 , 5
    k = INT ( ( u ( i ) - umin ) / resu )
    if ( k .ge. 0 .and. k .lt. nbins_u ) du ( it , i , k ) = du ( it , i , k ) + 1.0_dp
  enddo

  return

END SUBROUTINE efg_stat_add

! *********************** SUBROUTINE efg_stat_write ****************************
!> \brief
!! normalised distributions ( integral = 1 ) per type , column 1 = all ions
! ******************************************************************************
SUBROUTINE efg_stat_write

  USE config,           ONLY :  ntype , atypei
  USE io,               ONLY :  kunit_DTVZZFF , kunit_DTETAFF , kunit_DTIBUFF

  implicit none

  integer :: it , k , i
  real(kind=dp) :: s

  if ( .not. ionode ) return

  do it = 0 , ntype
    s = SUM ( dvzz ( it , : ) ) * resvzz
    if ( s .gt. 0.0_dp ) dvzz ( it , : ) = dvzz ( it , : ) / s
    s = SUM ( deta ( it , : ) ) * reseta
    if ( s .gt. 0.0_dp ) deta ( it , : ) = deta ( it , : ) / s
    do i = 1 , 5
      s = SUM ( du ( it , i , : ) ) * resu
      if ( s .gt. 0.0_dp ) du ( it , i , : ) = du ( it , i , : ) / s
    enddo
  enddo

  OPEN ( kunit_DTVZZFF , file = 'DTVZZFF' )
  WRITE ( kunit_DTVZZFF , '(a,20a16)' ) '#            vzz ' , 'ALL' , ( atypei ( it ) , it = 1 , ntype )
  do k = 0 , nbins_vzz - 1
    WRITE ( kunit_DTVZZFF , '(21e16.8)' ) vzzmin + ( REAL ( k , kind = dp ) + 0.5_dp ) * resvzz , ( dvzz ( it , k ) , it = 0 , ntype )
  enddo
  CLOSE ( kunit_DTVZZFF )

  OPEN ( kunit_DTETAFF , file = 'DTETAFF' )
  WRITE ( kunit_DTETAFF , '(a,20a16)' ) '#            eta ' , 'ALL' , ( atypei ( it ) , it = 1 , ntype )
  do k = 0 , nbins_eta - 1
    WRITE ( kunit_DTETAFF , '(21e16.8)' ) ( REAL ( k , kind = dp ) + 0.5_dp ) * reseta , ( deta ( it , k ) , it = 0 , ntype )
  enddo
  CLOSE ( kunit_DTETAFF )

  OPEN ( kunit_DTIBUFF , file = 'DTIBUFF' )
  WRITE ( kunit_DTIBUFF , '(a)' ) '# U_i distributions : columns U1 .. U5 for ALL , then for each type'
  WRITE ( kunit_DTIBUFF , '(a,20a16)' ) '#              U ' , 'ALL' , ( atypei ( it ) , it = 1 , ntype )
  do k = 0 , nbins_u - 1
    WRITE ( kunit_DTIBUFF , '(101e16.8)' ) umin + ( REAL ( k , kind = dp ) + 0.5_dp ) * resu , &
                                           ( ( du ( it , i , k ) , i = 1 , 5 ) , it = 0 , ntype )
  enddo
  CLOSE ( kunit_DTIBUFF )

  return

END SUBROUTINE efg_stat_write

END MODULE efg
! ===== fmV =====
