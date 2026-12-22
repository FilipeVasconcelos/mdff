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
!#define debug
!#define intermediate_config
!#define debug_m1qn3
! ======= Hardware =======

! *********************** MODULE opt *******************************************
!
!> \brief
!!  optimisation module : 
!!  this module initialize three different optimization methods:
!!           - sastry
!!           - lbfgs
!!           - m1qn3
!
!> \note
!!  drivers are defined therein but main routines are outside 
!
! ******************************************************************************
MODULE opt

  USE io,                       ONLY :  stdin , stdout , ionode, ioprint, ioprintnode
  USE constants,                ONLY :  dp
  USE mpimdff

  implicit none

  logical :: lforce              !< calculate force of the optimized configuration
  logical :: opt_traj            !< write every iterate of the minimisation to OPTFF (as mdff23)

  integer :: nconf               !< number of configurations in TRAJFF  
  integer :: nmaxopt             !< number of configurations optimized  
  integer :: nperiodopt          !< (internal) period between optimized points
  integer :: nopt_print 
  integer :: ncycle              !< optvar = 'all' : maximum number of positions / cell cycles

  real(kind=dp) :: epsrel_m1qn3  !< gradient stop criterion for m1qn3
  real(kind=dp) :: epsrel_lbfgs  !< gradient stop criterion for lbfgs

  ! =========================================
  !     optimization algorithm
  ! =========================================
  character(len=60) :: optalgo    !< algorithm used during optimization 
  character(len=60) :: optalgo_allowed(3)
  data                 optalgo_allowed  / 'sastry' , 'lbfgs' , 'm1qn3' /


  character(len=3) :: optvar    !< 
  character(len=3) :: optvar_allowed(3)
  data                 optvar_allowed  / 'pos' , 'cel' , 'all'/

  ! =========================================
  !  cell relaxation (optvar = 'cel') : homogeneous deformation M = 1 + eps
  !  of the reference cell and positions, A = M A0 , r = M r0
  ! =========================================
  real(kind=dp)                            :: cel_A0 ( 3 , 3 ) , cel_omega0
  real(kind=dp)                            :: cel_utail0 , cel_ptail0 , cel_pvtail0
  real(kind=dp), dimension(:), allocatable :: cel_rx0 , cel_ry0 , cel_rz0
  

CONTAINS

! *********************** SUBROUTINE opt_init **********************************
!
!> \brief
!! optimisation initialisation
!
! ******************************************************************************
SUBROUTINE opt_init

  implicit none
 
  integer            :: ioerr 
  character(len=132) :: filename

  namelist /opttag/ optalgo       , &
                    nconf         , & 
                    nopt_print    , &
                    epsrel_m1qn3  , & 
                    epsrel_lbfgs  , & 
                    lforce        , &
                    optvar        , &
                    opt_traj      , &
                    ncycle        , &
                    nmaxopt       

  ! ===============================
  !  set default values to opttag
  ! ===============================
  CALL opt_default_tag
  ! =======================
  !  read opttag namelist
  ! =======================
  CALL getarg ( 1 , filename )
  OPEN ( stdin , file = filename )
  READ ( stdin , opttag ,iostat=ioerr)
  if ( ioerr .lt. 0 )  then
   io_node WRITE ( stdout, '(a)') 'ERROR reading input_file : opttag section is absent'
   STOP
  elseif ( ioerr .gt. 0 )  then
   io_node WRITE ( stdout, '(a,i8)') 'ERROR reading input_file : opttag wrong tag'
   STOP
  endif

  CLOSE  ( stdin )
  ! ======================
  !  check readed opttag
  ! ======================
  CALL opt_check_tag
  ! ======================
  !  print info on opttag
  ! ======================
  CALL opt_print_info(stdout)

  return

END SUBROUTINE opt_init



! *********************** SUBROUTINE opt_default_tag ***************************
!
!> \brief
!! set default values to vacf tag
!
! ******************************************************************************
SUBROUTINE opt_default_tag

  implicit none

  ! ================
  !  default values
  ! ================
  optalgo      = 'sastry' 
  nconf        = 0
  nmaxopt      = 1 
  epsrel_m1qn3 = 1.0e-5
  epsrel_lbfgs = 1.0e-5
  lforce       = .true.
  nopt_print   = 2
  optvar       = 'pos'
  opt_traj     = .false.
  ncycle       = 20

  return 
 
END SUBROUTINE opt_default_tag


! *********************** SUBROUTINE opt_check_tag *****************************
!
!> \brief
!! check opt tag values
!
! ******************************************************************************
SUBROUTINE opt_check_tag

  implicit none

  CALL check_allowed_tags( size( optalgo_allowed ), optalgo_allowed, optalgo, 'in optag','optalgo' ) 

  CALL check_allowed_tags( size( optvar_allowed ), optvar_allowed, optvar, 'in optag','optvar' ) 
  ! the cell is only relaxed with m1qn3
  if ( optvar .ne. 'pos' .and. optalgo .ne. 'm1qn3' ) then
    io_node WRITE ( stdout , '(a)' ) 'ERROR optvar = cel or all needs optalgo = m1qn3'
    STOP
  endif

  nperiodopt = nconf/nmaxopt
  if ( nperiodopt .lt. 1) nperiodopt = 1

  return

END SUBROUTINE opt_check_tag

! *********************** SUBROUTINE opt_print_info ****************************
!
!> \brief
!! print optimisation information to standard output
!
! ******************************************************************************
SUBROUTINE opt_print_info(kunit) 

  implicit none
 
  ! local
  integer :: kunit       

  if ( ionode ) then
                               separator(kunit) 
                               blankline(kunit) 
                               WRITE ( kunit ,'(a)')       'minimisation (Inherent Structures)                           ' 
                               blankline(kunit) 
       if ( optalgo .eq. 'sastry' )  then
                               WRITE ( kunit ,'(a)')       'Line mini. via cubic extrapolation of potential '
                               WRITE ( kunit ,'(a)')       'Determines IS via unconstrained optimization    '
                               WRITE ( kunit ,'(a)')       'Original author S. Sastry JNCASR '
                               WRITE ( kunit ,'(a)')       'readapted by FMV'
                               blankline(kunit) 
                               WRITE ( kunit ,'(a)')       'Steppest Method '
       endif
       if ( optalgo .eq. 'lbfgs' )  then
                               WRITE ( kunit ,'(a)')       'Limited memory BFGS method for large scale optimisation'
                               WRITE ( kunit ,'(a)')       'Author: J. Nocedal   *** July 1990 ***'
                               WRITE ( kunit ,'(a)')       'driver by FMV'
                               WRITE ( kunit ,'(a,f12.5)') 'relative precision on the gradient',epsrel_lbfgs
       endif
       if ( optalgo .eq. 'm1qn3' )  then
                               WRITE ( kunit ,'(a)')       'M1QN3, Version 3.3, October 2009'
                               WRITE ( kunit ,'(a)')       'Authors: Jean Charles Gilbert, Claude Lemarechal, INRIA.'
                               WRITE ( kunit ,'(a)')       'Copyright 2008, 2009, INRIA.'
                               WRITE ( kunit ,'(a)')       'M1QN3 is distributed under the terms of the GNU General Public  License.'
                               WRITE ( kunit ,'(a)')       'driver by FMV'
                               blankline(kunit) 
                               WRITE ( kunit ,'(a)')       'reverse communication and DIS ( see m1qn3 driver and documentation) ' 
                               WRITE ( kunit ,'(a,f12.5)') 'relative precision on the gradient',epsrel_m1qn3
       endif

                               blankline(kunit) 
                               WRITE ( kunit ,'(a)')       'periodic boundary conditions'
                               blankline(kunit) 
                               WRITE ( kunit ,'(a)')       'read configuration from file          :   TRAJFF'
                               WRITE ( kunit ,'(a)')       'save IS thermo. properties into file  :   ISTHFF' 
                               WRITE ( kunit ,'(a)')       'save IS configurations into file      :   ISCFF '  
       if ( opt_traj )         WRITE ( kunit ,'(a)')       'save minimisation path into file      :   OPTFF '
                               blankline(kunit) 
                               WRITE ( kunit ,'(a,i5)')    'number of config. in TRAJFF         =     ',nconf          
                               WRITE ( kunit ,'(a,i5)')    'maximum of config. to be minimized  =     ',nmaxopt           
                               WRITE ( kunit ,'(a,i5)')    'minimized every config.             =     ',nperiodopt
                               blankline(kunit) 
                               WRITE ( kunit ,'(a)')       '=============================================================' 
  endif 


  return

END SUBROUTINE opt_print_info


! *********************** SUBROUTINE opt_main **********************************
!
!> \brief
!! driver of optimisation methods
!
! ******************************************************************************
SUBROUTINE opt_main 

  USE config,           ONLY :  system , natm , ntype , rx , ry , rz , vx , vy ,vz , fx , fy , fz , &
                                atype  , rhoN , config_alloc , simu_cell , &
                                atypei , itype, natmi , qia , dipia , ipolar, coord_format_allowed , atom_dec, read_traj , read_traj_header , verlet_coul , verlet_vdw, write_CONTFF
  USE control,          ONLY :  myrank , numprocs , lcoulomb , iscff_format , itraj_format , trajff_data,cutlongrange,cutshortrange , lvnlist
  USE io,               ONLY :  kunit_TRAJFF , kunit_ISTHFF , kunit_ISCFF , kunit_OPTFF
  USE thermodynamic,    ONLY :  u_tot , pressure_tot , calc_thermo
  USE constants,        ONLY :  dzero
  USE cell,             ONLY :  lattice , dirkar
  USE field,            ONLY :  field_init
  USE coulomb,          ONLY :  km_coul
  USE engforce_driver,  ONLY :  engforce
  USE time,             ONLY :  opttimetot

  implicit none

  ! local 
  integer           :: ia , it , ic, neng, iter, nopt , ierr, ii , itot
  real(kind=dp)     :: phigrad, pressure0, pot0, Eis, Eprev
  real(kind=dp)     :: ttt1,ttt2
  real(kind=dp)     :: ttt1p,ttt2p

#ifdef MPI
  ttt1 = MPI_WTIME(ierr)
#endif

  nopt=0
 
  OPEN (UNIT = kunit_ISTHFF ,FILE = 'ISTHFF')
  OPEN (UNIT = kunit_ISCFF  ,FILE = 'ISCFF') 
  if ( ionode .and. opt_traj ) OPEN (UNIT = kunit_OPTFF  ,FILE = 'OPTFF') 

    
  io_node WRITE ( kunit_ISTHFF , '(a)' )                '#neng: evaluation of force'
  io_node WRITE ( kunit_ISTHFF , '(a8,3a20,2a8,2a20)') &
  "# config","eIS","grad","Pres","Iter","Neng","u_initial","Press_initial"
  
  if ( itraj_format .ne. 0 ) OPEN ( UNIT = kunit_TRAJFF  , FILE = 'TRAJFF' )
  if ( itraj_format .eq. 0 ) OPEN ( UNIT = kunit_TRAJFF  , FILE = 'TRAJFF' , form = 'unformatted')
  CALL read_traj_header( kunit_TRAJFF , itraj_format )
  if ( itraj_format .ne. 0 ) OPEN ( UNIT = kunit_TRAJFF  , FILE = 'TRAJFF' )
  if ( itraj_format .eq. 0 ) OPEN ( UNIT = kunit_TRAJFF  , FILE = 'TRAJFF' , form = 'unformatted')
     
  CALL lattice (simu_cell)
  rhoN = REAL ( natm , kind = dp )  / simu_cell%omega 

  CALL print_general_info( stdout )

  ! ===================================
  !  here we know natm, then alloc 
  !  and decomposition can be applied 
  ! ================================== 
  CALL config_alloc 
  CALL field_init
                  CALL do_split ( natm       , myrank , numprocs , atom_dec        , 'atoms' )
  ! the reciprocal-space Ewald sum loops over km_coul%kpt_dec : without this
  ! split (done in mdff.f90 for calc='md' only) the k range was undefined
  if ( lcoulomb ) CALL do_split ( km_coul%nk , myrank , numprocs , km_coul%kpt_dec ,'k-pts' )

  conf : do ic = 1, nconf
    ioprint = .true.
    if ( ionode ) ioprintnode = .true.

#ifdef MPI
    ttt1p = MPI_WTIME(ierr)
#endif
    ! ===================================
    !  read config from trajectory file
    ! ===================================
    CALL read_traj ( kunit_TRAJFF , itraj_format , trajff_data ) 

    CALL lattice (simu_cell)
    rhoN = REAL ( natm , kind = dp )  / simu_cell%omega

    CALL typeinfo_init  
    verlet_vdw%listname='vdw'
    verlet_vdw%cut = cutshortrange
    verlet_coul%listname='coul'
    verlet_coul%cut=cutlongrange
    if ( lvnlist )    CALL vnlist_pbc

    if ( ( MOD ( ic , nperiodopt ) .eq. 0) .or. nopt.lt.nmaxopt ) then 
      nopt=nopt+1 
      ! =======================
      !  calc initial thermo  
      ! =======================  
      neng = 0
      CALL engforce
      CALL calc_thermo
      pot0 = u_tot 
      pressure0 = pressure_tot

      ! ====================================
      !  main routine for the optimisation
      ! ====================================
      if (optalgo.eq.'sastry') then 
        if ( ionode ) then
          blankline(stdout)
          WRITE ( stdout ,'(a,2f16.8)')      'initial energy&pressure  = ',pot0,pressure0
          WRITE ( stdout ,'(a)')             '    its       grad              ener'
        endif
        CALL sastry ( iter , Eis , phigrad , neng )
      endif


      if (optalgo.eq.'lbfgs') then
        if ( ionode ) then
          blankline(stdout)
          WRITE ( stdout ,'(a,2f16.8)')      'initial energy&pressure  = ',pot0,pressure0
          WRITE ( stdout ,'(a)')             '    its       grad              ener'
        endif
        CALL lbfgs_driver ( iter, Eis , phigrad )
        neng = iter ! the number of function call is iter
      endif


       if (optalgo.eq.'m1qn3') then
        if ( ionode ) then
          blankline(stdout)
          WRITE ( stdout ,'(a,2f16.8)')      'initial energy&pressure  = ',pot0,pressure0
          WRITE ( stdout ,'(a)')             '    its       grad              ener'
        endif
        CALL write_CONTFF 
        if  ( optvar == 'pos' ) then
          CALL m1qn3_driver ( iter, Eis , phigrad , 'pos' )
        else if ( optvar == 'cel' ) then
          CALL m1qn3_driver ( iter, Eis , phigrad , 'cel' )
        else if ( optvar == 'all' ) then
          ! positions and cell alternated until the energy does not change
          Eprev = pot0
          itot  = 0
          do ii = 1 , ncycle
            CALL m1qn3_driver ( iter, Eis , phigrad , 'pos' )
            itot = itot + iter
            CALL m1qn3_driver ( iter, Eis , phigrad , 'cel' )
            itot = itot + iter
            CALL calc_thermo
            io_node WRITE ( stdout , '(a,i4,a,f20.12,a,f16.8,a,e12.4)' ) &
            'cycle ',ii,' : U = ',Eis,'  V = ',simu_cell%omega,'  P = ',pressure_tot
            if ( ABS ( Eis - Eprev ) .le. 1e-10_dp * ABS ( Eis ) ) exit
            Eprev = Eis
          enddo
          iter = itot ! total number of function calls
        endif
        neng = iter ! the number of function call is iter

      endif

      CALL calc_thermo  
      ! ================================
      !  write final thermodynamic info 
      ! ================================
      if ( ionode ) then
        WRITE ( stdout , '(a,2e20.8)' )      '   final energy&pressure = ',Eis,pressure_tot
        WRITE ( kunit_ISTHFF , '(i8,3f20.12,2i8,2f20.12)' ) &
        ic , Eis , phigrad , pressure_tot , iter , neng , pot0 , pressure0
        blankline(stdout)
        blankline(stdout)
      endif
      
      ! ===========================================
      !  calculated forces (they should be small) 
      ! ===========================================
      if ( lforce ) CALL engforce
      ! =============================================
      !  write IS structures
      !  new configurations are stored in rx ,ry ,rz, fx , fy ,fz
      ! =============================================         
      if ( ionode ) then   
        if ( iscff_format .ne. 0 ) then
          WRITE ( kunit_ISCFF , * ) natm 
          WRITE ( kunit_ISCFF , * ) system 
          WRITE ( kunit_ISCFF , * ) simu_cell%A(1,1) , simu_cell%A(2,1) , simu_cell%A(3,1)
          WRITE ( kunit_ISCFF , * ) simu_cell%A(1,2) , simu_cell%A(2,2) , simu_cell%A(3,2)
          WRITE ( kunit_ISCFF , * ) simu_cell%A(1,3) , simu_cell%A(2,3) , simu_cell%A(3,3)
          WRITE ( kunit_ISCFF , * ) ntype 
          WRITE ( kunit_ISCFF , * ) ( atypei ( it ) , it = 1 , ntype )
          WRITE ( kunit_ISCFF , * ) ( natmi  ( it ) , it = 1 , ntype )
          WRITE ( kunit_ISCFF , * ) ' Cartesian'
          do ia = 1 , natm 
            WRITE ( kunit_ISCFF ,'(A2,9F20.12)') &
            atype ( ia ) , rx ( ia ) , ry ( ia ) , rz ( ia ) , dzero,dzero,dzero, fx ( ia ) , fy ( ia ) , fz ( ia )
          enddo       
        endif
        if ( iscff_format .eq. 0 ) then
          WRITE ( kunit_ISCFF ) natm
          WRITE ( kunit_ISCFF ) system
          WRITE ( kunit_ISCFF ) simu_cell%A(1,1) , simu_cell%A(2,1) , simu_cell%A(3,1)
          WRITE ( kunit_ISCFF ) simu_cell%A(1,2) , simu_cell%A(2,2) , simu_cell%A(3,2)
          WRITE ( kunit_ISCFF ) simu_cell%A(1,3) , simu_cell%A(2,3) , simu_cell%A(3,3)
          WRITE ( kunit_ISCFF ) ntype 
          WRITE ( kunit_ISCFF ) ( atypei ( it ) , it = 1 , ntype )
          WRITE ( kunit_ISCFF ) ( natmi  ( it ) , it = 1 , ntype )
          WRITE ( kunit_ISCFF ) 'C'
          WRITE ( kunit_ISCFF ) rx , ry , rz , vx , vy , vz ,fx , fy , fz 
        endif
      endif

#ifdef MPI
    ttt2p = MPI_WTIME(ierr)
    io_node WRITE ( stdout , 110 ) 'config : ',ic,' OPT  ', ttt2p - ttt1p  
#endif

    endif ! nperiod         


  enddo conf 

  CLOSE( kunit_ISCFF )
  CLOSE( kunit_ISTHFF )
  CLOSE( kunit_TRAJFF )
  if ( ionode .and. opt_traj ) CLOSE( kunit_OPTFF )

#ifdef MPI
  ttt2 = MPI_WTIME(ierr)
  opttimetot = opttimetot + (ttt2-ttt1) 
#endif

  return

110   FORMAT(2X,A8,I4,A20,' :  cpu time',F9.2)

END SUBROUTINE opt_main


! *********************** SUBROUTINE sastry ***********************************
!
!> \brief
!! Line minimizations via cubic extrapolation of potential. 
!! determines inherent structure via unconstrained optimization
!
!> \author
!! S. Sastry.   
!
! ******************************************************************************
SUBROUTINE sastry ( iter , Eis , phigrad , neng )

  USE config,                   ONLY :  natm , rx , ry , rz , fx , fy , fz , write_trajff_xyz
  USE thermodynamic,            ONLY :  u_tot      
  USE engforce_driver,          ONLY :  engforce

  implicit none

  ! global
  integer :: iter, neng
  real(kind=dp) :: Eis, phigrad, vir
  
  ! local 
  integer :: ia , ja , kl
  integer :: itmax , nskp , ik , its , nstep
  real(kind=dp) ftol , epsilon
  real(kind=dp) umag ,ds , dsk , dutol , ukeep , x0 , u0 , f1_dp
  real(kind=dp) x1 , u1 , f1d1 , uprev , dx , dx2 , dx3 , xsol , f1ds
  real(kind=dp) uppcub , u3pcub , x1sol , x2sol , curv1 , curv2 , usol , u2
  real(kind=dp) u2pdis , adx , dd1 , dd2 , gg , dgg , gam

  real(kind=dp), dimension(:), allocatable :: gx  , gy  , gz
  real(kind=dp), dimension(:), allocatable :: hx  , hy  , hz
  real(kind=dp), dimension(:), allocatable :: xix , xiy , xiz
  real(kind=dp), dimension(:), allocatable :: fx_sum, fy_sum, fz_sum
  real(kind=dp), dimension(:), allocatable :: xtmp , ytmp , ztmp
 
  allocate( gx(natm) , gy(natm)  ,gz(natm) )
  allocate( hx(natm) , hy(natm) , hz(natm) )
  allocate( xix(natm) , xiy(natm) , xiz(natm) ) 
  allocate( fx_sum(natm), fy_sum(natm), fz_sum(natm) )
  allocate( xtmp(natm), ytmp(natm), ztmp(natm) )

  xtmp = 0.0_dp
  ytmp = 0.0_dp
  ztmp = 0.0_dp
 
 
  ftol = tiny(1.0_dp) 
  epsilon = 1.0E-14
  itmax = 10000
  nskp = 1
  nstep = 0
  CALL engforce
  neng = neng + 1

  umag = 0.0_dp
  do ja = 1 , natm
    xix ( ja ) = - fx  ( ja )
    xiy ( ja ) = - fy  ( ja )
    xiz ( ja ) = - fz  ( ja )
    gx  ( ja ) = - xix ( ja )          
    gy  ( ja ) = - xiy ( ja )
    gz  ( ja ) = - xiz ( ja )
    hx  ( ja ) =   gx  ( ja )
    hy  ( ja ) =   gy  ( ja )
    hz  ( ja ) =   gz  ( ja )
    xix ( ja ) =   hx  ( ja )
    xiy ( ja ) =   hy  ( ja )
    xiz ( ja ) =   hz  ( ja )
    umag = umag + xix ( ja ) * xix ( ja ) + xiy ( ja ) * xiy ( ja ) + xiz ( ja ) * xiz ( ja )
  enddo

  umag = SQRT (umag)
  do ja = 1, natm
    xix ( ja ) = xix ( ja ) / umag
    xiy ( ja ) = xiy ( ja ) / umag
    xiz ( ja ) = xiz ( ja ) / umag
  END do

  ik = 0
  ds = 0.2_dp
  dsk = ds
  dutol = 1.0e-12

  kl = 1
  do its = 1,itmax

    if ( opt_traj ) CALL write_OPTFF

#ifdef intermediate_config
           xtmp = rx
           ytmp = ry
           ztmp = rz
           CALL write_trajff_xyz
           rx = xtmp
           ry = ytmp
           rz = ztmp
#endif 


    phigrad = 0.0_dp
    do ia = 1, natm
      phigrad = phigrad + fx ( ia ) * fx ( ia ) + fy ( ia ) * fy ( ia ) + fz ( ia ) * fz ( ia )
    enddo!

    if ( ionode .and. MOD ( its , kl ) .eq. 0 ) then
      WRITE (stdout,'(2i6,2E20.8,i6)') its , nstep , phigrad , u_tot
      kl = nopt_print * kl 
      ! ioprint condition
      ioprint = .true.
      if ( ionode ) ioprintnode = .true.
    else
      ioprint = .false.
      ioprintnode = .false.
!#ifdef debug
!  call print_config_sample(its,0)
!#endif
    endif

    iter = its
    ukeep = u_tot
    x0 = 0.0_dp
    u0 = u_tot
    f1_dp = 0.0_dp
    do ia = 1, natm
      f1_dp = f1_dp + fx ( ia ) * xix ( ia ) + fy ( ia ) * xiy ( ia ) + fz ( ia ) * xiz ( ia )
    enddo
    f1_dp = - f1_dp


!C  reset search direction to steepest descent direction 
    if (f1_dp.ge.0.0) then
      io_node WRITE (stdout, * ) 'RESETTING SEARCH DIRECTION'
      umag = 0.0_dp
      do ja = 1 , natm
        xix ( ja ) = - fx  ( ja )
        xiy ( ja ) = - fy  ( ja )
        xiz ( ja ) = - fz  ( ja )
        gx  ( ja ) = - xix ( ja )          
        gy  ( ja ) = - xiy ( ja )
        gz  ( ja ) = - xiz ( ja )
        hx  ( ja ) =   gx  ( ja )
        hy  ( ja ) =   gy  ( ja )
        hz  ( ja ) =   gz  ( ja )
        xix ( ja ) =   hx  ( ja )
        xiy ( ja ) =   hy  ( ja )
        xiz ( ja ) =   hz  ( ja )
        umag = umag + xix ( ja ) * xix ( ja ) + xiy ( ja ) * xiy ( ja ) + xiz ( ja ) * xiz ( ja )
      enddo
      umag = SQRT (umag)
      do ja = 1, natm
        xix ( ja ) = xix ( ja ) / umag
        xiy ( ja ) = xiy ( ja ) / umag
        xiz ( ja ) = xiz ( ja ) / umag
      enddo
      ukeep = u_tot
      x0 = 0.0_dp
      u0 = u_tot
      f1_dp = 0.0_dp
      do ia = 1, natm
        f1_dp = f1_dp + fx ( ia ) * xix ( ia ) + fy ( ia ) * xiy ( ia ) + fz ( ia ) * xiz ( ia )
      enddo
      f1_dp = - f1_dp
    endif

    x1 = ds 

    CALL eforce1d ( x1 , u1 , vir , f1d1 , xix , xiy , xiz , neng )
    nstep = 0
    uprev = MIN ( u1 , u0 )
777 nstep = nstep + 1

    dx = x1 - x0
    dx2 = dx * dx
    dx3 = dx * dx2

    if (nstep.gt.100) then !nstep

      if ( MIN ( u0 , u1 ) .gt. ukeep ) then
        Eis = u0
        deallocate( gx  , gy  , gz )
        deallocate( hx  , hy  , hz )
        deallocate( xix , xiy , xiz )
        deallocate( fx_sum, fy_sum, fz_sum )
        deallocate( xtmp , ytmp , ztmp  )
        return
      else 
        if ( u0 .lt. u1 ) then
          CALL eforce1d ( x0 , u0 , vir , f1_dp , xix , xiy , xiz , neng )
          xsol = x0 
          u_tot = u0 
          f1ds = f1_dp
        else 
          xsol = x1
          u_tot = u1
          f1ds = f1d1 
        endif

        do ia = 1 , natm
          rx ( ia ) = rx ( ia ) + xsol * xix ( ia)
          ry ( ia ) = ry ( ia ) + xsol * xiy ( ia)
          rz ( ia ) = rz ( ia ) + xsol * xiz ( ia )
        enddo

      endif
      goto 676
    endif


    if (f1_dp * f1d1.lt.0.0_dp) then !f1_dp * f1d1.lt.0.0_dp
      uppcub = (2.0_dp/dx2) * (3.0_dp * (u1 - u0) - (f1d1 + 2.0_dp * f1_dp) * dx)
      u3pcub = ( - 12.0_dp/(dx3)) * ((u1 - u0) - (f1d1 + f1_dp) * (dx/2.0_dp))

      x1sol = - uppcub + SQRT (uppcub * uppcub - 2.0_dp * u3pcub * f1_dp)
      x1sol = x1sol/u3pcub
      x2sol = - uppcub -  SQRT (uppcub * uppcub - 2.0_dp * u3pcub * f1_dp)
      x2sol = x2sol/u3pcub
              
      curv1 = uppcub + u3pcub * x1sol 
      curv2 = uppcub + u3pcub * x2sol 

      if (curv1.gt.0.0_dp) xsol = x1sol + x0
      if (curv2.gt.0.0_dp) xsol = x2sol + x0

      dx = xsol - x0 
      dx2 = dx * dx
      dx3 = dx * dx2

      usol = u0 + f1_dp * dx + (uppcub * dx2/2.0_dp) + (u3pcub * dx3/6.0_dp)

!C    this is to make sure u2 is not > ukeep
524   CALL eforce1d ( xsol , u2 , vir , f1ds , xix , xiy , xiz , neng ) 


      if (u2.gt.ukeep) then
        xsol = x0 + (xsol - x0)/2.0_dp
        goto 524
      endif

      if ((ABS ((uprev - u2)/u2)).lt.dutol) then

        do ia = 1 , natm
          rx ( ia ) = rx ( ia ) + xsol * xix ( ia )
          ry ( ia ) = ry ( ia ) + xsol * xiy ( ia )
          rz ( ia ) = rz ( ia ) + xsol * xiz ( ia )
        enddo

        u_tot = u2 
        ds = xsol
        if (xsol.le.1.0e-8) ds = 1.0e-8
        goto 676
      else 

        if (f1_dp * f1ds.le.0.0_dp) then
          x1 = xsol 
          u1 = u2 
          f1d1 = f1ds
        else
          x0 = xsol 
          u0 = u2
          f1_dp = f1ds 
        endif
        uprev = MIN (u0,u1)
        goto 777
      endif
              
    else !f1_dp * f1d1.lt.0.0_dp

      u2pdis = (f1d1 - f1_dp)/(x1 - x0)
      adx = ABS (x1 - x0)

      if (u2pdis.gt.0.0_dp) then
        xsol = x0 -  f1_dp/u2pdis
        if (ABS (xsol - x0).gt.3.0_dp * adx)then
          xsol = x0 + 3.0_dp * adx
        endif
      else
!c      xsol = x0 -  (f1_dp/ABS (f1_dp)) * 1.50_dp * adx
        xsol = x0 + 1.50_dp * adx
      endif

!C    upto here define xsol 

!C    now make sure usol < ukeep
525   CALL eforce1d ( xsol , u2 , vir , f1ds , xix , xiy , xiz , neng )


      if (u2.gt.ukeep)then
        xsol = x0 + (xsol - x0)/2.0_dp
        goto 525
      endif


      if ((ABS ((uprev - u2)/u2).lt.dutol)) then

        do ia = 1, natm
          rx ( ia ) = rx ( ia ) + xsol * xix ( ia )
          ry ( ia ) = ry ( ia ) + xsol * xiy ( ia )
          rz ( ia ) = rz ( ia ) + xsol * xiz ( ia )
        END do

        u_tot = u2
        ds = xsol

        if (xsol.le.1.0e-8) ds = 1.0e-8

        goto 676
      END if

!C    next pick x0 to be lowest x with negative f 

      if (u1.lt.u0)then
        x0 = x1
        u0 = u1
        f1_dp = f1d1
      END if

      x1 = xsol
      u1 = u2
      f1d1 = f1ds 

      uprev = MIN (u0,u1)

      goto 777 
      
    endif
              
676 continue 
           

    DD1 = 2.0_dp * ABS ( ukeep - u_tot) 
    DD2 = ftol * ( ABS ( ukeep) + ABS ( u_tot ) + epsilon)

    if ( DD1 .LE. DD2) then 
      CALL engforce
      neng = neng + 1

      Eis = u_tot
      phigrad = 0.0_dp
      do ia = 1, natm
        phigrad = phigrad + fx ( ia ) * fx ( ia ) + fy ( ia ) * fy ( ia ) + fz ( ia ) * fz ( ia )
      enddo

      if ( ionode ) then
        WRITE ( stdout,'(2i6,2E20.8,i6)') its,nstep,phigrad,u_tot
        WRITE ( stdout , '(a,i5,a)' ) 'minimum reached in ',its,' iterations'
      endif
      deallocate( fx_sum, fy_sum, fz_sum )
      return
    else
      if ( ABS (1.0_dp - u_tot/ukeep).lt.dutol)then
        dutol = ABS (1.0_dp - u_tot/ukeep)
      endif
    endif
           
    gg = 0.0_dp
    dgg = 0.0_dp
    do ja = 1 , natm
      xix ( ja ) = - fx ( ja )
      xiy ( ja ) = - fy ( ja )
      xiz ( ja ) = - fz ( ja )
      gg = gg + gx ( ja ) * gx ( ja ) + gy ( ja ) * gy ( ja ) + gz ( ja ) * gz ( ja )
      dgg = dgg + ( xix ( ja ) + gx ( ja ) ) * xix ( ja ) +  &
              ( xiy ( ja ) + gy ( ja ) ) * xiy ( ja ) +  &
              ( xiz ( ja ) + gz ( ja ) ) * xiz ( ja )
    enddo
    if (gg .eq. 0.0_dp) then 
      deallocate( gx  , gy  , gz )
      deallocate( hx  , hy  , hz )
      deallocate( xix , xiy , xiz )
      deallocate( fx_sum, fy_sum, fz_sum )
      deallocate( xtmp , ytmp , ztmp  )
      return
    endif
    gam = dgg / gg
    umag = 0.0_dp
    do ja = 1 , natm
      gx  ( ja ) = - xix ( ja )
      gy  ( ja ) = - xiy ( ja )
      gz  ( ja ) = - xiz ( ja )
      hx  ( ja ) =   gx  ( ja ) + gam * hx ( ja )
      hy  ( ja ) =   gy  ( ja ) + gam * hy ( ja )
      hz  ( ja ) =   gz  ( ja ) + gam * hz ( ja )
      xix ( ja ) =   hx  ( ja )
      xiy ( ja ) =   hy  ( ja )
      xiz ( ja ) =   hz  ( ja )
      umag = umag + xix ( ja ) * xix ( ja ) + xiy ( ja ) * xiy ( ja ) + xiz ( ja ) * xiz ( ja )
    enddo
           
    umag = SQRT (umag)
    do ja = 1, natm
      xix ( ja ) = xix ( ja ) / umag
      xiy ( ja ) = xiy ( ja ) / umag
      xiz ( ja ) = xiz ( ja ) / umag
    enddo

  enddo 


  deallocate( gx  , gy  , gz )
  deallocate( hx  , hy  , hz )
  deallocate( xix , xiy , xiz )
  deallocate( fx_sum, fy_sum, fz_sum )
  deallocate( xtmp , ytmp , ztmp  )

  return

END SUBROUTINE sastry     


! *********************** SUBROUTINE eforce1d **********************************
!
!> \brief
!! one dimensional minimal search for the sastry otpmisation routine 
!
!> \author 
!! S. Sastry
!
!> \note
!! adapted for mdff by FMV
!
! ******************************************************************************
SUBROUTINE eforce1d( x , pot , vir , f1d , xix , xiy , xiz , neng ) 

  USE config,                   ONLY :  natm, rx, ry, rz, fx, fy, fz
  USE thermodynamic,            ONLY :  vir_tot , u_tot , calc_thermo
  USE engforce_driver,          ONLY :  engforce

  implicit none

  ! global
  real(kind=dp) :: pot ,vir, x, f1d
  real(kind=dp) :: xix(natm),xiy(natm),xiz(natm)
  
  ! local
  integer :: ia 
  integer :: neng
  real(kind=dp), dimension(:), allocatable :: fx_sum, fy_sum, fz_sum
  real(kind=dp), dimension(:), allocatable :: rxt, ryt, rzt
  real(kind=dp), dimension(:), allocatable :: tmpx, tmpy ,tmpz

  allocate( fx_sum(natm), fy_sum(natm), fz_sum(natm) )
  allocate( rxt(natm), ryt(natm), rzt(natm) )
  allocate( tmpx(natm), tmpy(natm) ,tmpz(natm) )

  fx_sum = 0.0_dp
  fy_sum = 0.0_dp
  fz_sum = 0.0_dp
  rxt = 0.0_dp
  ryt = 0.0_dp
  rzt = 0.0_dp
  tmpx = 0.0_dp
  tmpy = 0.0_dp
  tmpz = 0.0_dp

  ! ===============
  !  search in 1D
  ! ===============
  do ia = 1 , natm
    rxt ( ia ) = rx ( ia ) + x * xix ( ia )
    ryt ( ia ) = ry ( ia ) + x * xiy ( ia )
    rzt ( ia ) = rz ( ia ) + x * xiz ( ia )
  end do
   
  tmpx = rx
  tmpy = ry
  tmpz = rz
  rx = rxt
  ry = ryt
  rz = rzt

  ! ====================
  !  warning ! only pbc
  ! ====================
  CALL engforce
  CALL calc_thermo
  vir = vir_tot
  pot = u_tot  
  neng = neng + 1

  rx = tmpx
  ry = tmpy
  rz = tmpz

  f1d = 0.0_dp
  do ia = 1 , natm
    f1d = f1d + fx ( ia ) * xix ( ia ) + fy ( ia ) * xiy ( ia ) + fz ( ia ) * xiz ( ia )
  end do
  f1d = - f1d


  deallocate( fx_sum, fy_sum, fz_sum )
  deallocate( rxt, ryt, rzt )
  deallocate( tmpx, tmpy, tmpz )

  return

END SUBROUTINE eforce1d 

! *********************** SUBROUTINE lbfgs_driver ******************************
!
!> \brief
!! this subroutine is a driver for the lbfgs subroutine (see file lbfgs.f90)
!
! Description:
!
!        LIMITED MEMORY BFGS METHOD FOR LARGE SCALE OPTIMIZATION
!                          JORGE NOCEDAL
!                        *** July 1990 ***
!
! 
!     This subroutine solves the unconstrained minimization problem
! 
!                      min F(x),    x= (x1,x2,...,xN),
!
!      using the limited memory BFGS method. The routine is especially
!      effective on problems involving a large number of variables. In
!      a typical iteration of this method an approximation Hk to the
!      inverse of the Hessian is obtained by applying M BFGS updates to
!      a diagonal matrix Hk0, using information from the previous M steps.
!      The user specifies the number M, which determines the amount of
!      storage required by the routine. The user may also provide the
!      diagonal matrices Hk0 if not satisfied with the default choice.
!      The algorithm is described in "On the limited memory BFGS method
!      for large scale optimization", by D. Liu and J. Nocedal,
!      Mathematical Programming B 45 (1989) 503-528.
! 
!      the routine CSRCH written by More' and Thuente.
!
! ******************************************************************************
SUBROUTINE lbfgs_driver ( icall, Eis , phigrad )

  USE config,                   ONLY :  natm, rx, ry, rz , fx , fy , fz 
  USE thermodynamic,            ONLY :  u_tot , u_lj_r , calc_thermo
  USE engforce_driver,          ONLY :  engforce
  USE control,                  ONLY :  lreducedN

  implicit none

  ! global
  integer :: icall
  real(kind=dp) :: Eis, phigrad

  ! local 
  integer :: ia , kl , itmax , its
  integer :: nrestart
  integer , parameter :: nrestart_max = 5   ! restarts allowed after a line search failure
  integer :: NWORK
  real(kind=dp) :: F,EPS,XTOL,GTOL,STPMIN,STPMAX
  integer :: IPRINT(2),IFLAG,N,M
  logical :: DIAGCO
  real(kind=dp), dimension (:), allocatable :: X , G , DIAG , W

  !==============================================================
  ! The driver for LBFGS must always declare LB2 as EXTERNAL
  !==============================================================
  external LB2
  common  /LB3/ GTOL,STPMIN,STPMAX

  !=====================================
  !  dimension of optimization problem
  !=====================================
  N=3*natm
  ALLOCATE ( X (N) ) 
  ALLOCATE ( G (N) )
  ALLOCATE ( DIAG (N) )
  !=================================================================================
  !  M is an INTEGER variable that must be set by the user to
  !  the number of corrections used in the BFGS update. It
  !  is not altered by the routine. Values of M less than 3 are
  !  not recommended; large values of M will result in excessive
  !  computing time. 3<= M <=7 is recommended. Restriction: M>0
  !=================================================================================
  M=5
  NWORK = N * ( 2 * M + 1 ) + 2*M
  ALLOCATE ( W (NWORK) )
  !=================================================================================
  !  IPRINT  is an INTEGER array of length two which must be set by the
  !             user.
  ! 
  !             IPRINT(1) specifies the frequency of the output:
  !                IPRINT(1) < 0 : no output is generated,
  !                IPRINT(1) = 0 : output only at first and last iteration,
  !                IPRINT(1) > 0 : output every IPRINT(1) iterations.
  ! 
  !             IPRINT(2) specifies the type of output generated:
  !                IPRINT(2) = 0 : iteration count, number of function 
  !                                evaluations, function value, norm of the
  !                                gradient, and steplength,
  !                IPRINT(2) = 1 : same as IPRINT(2)=0, plus vector of
  !                                variables and  gradient vector at the
  !                                initial point,
  !                IPRINT(2) = 2 : same as IPRINT(2)=1, plus vector of
  !                                variables,
  !                IPRINT(2) = 3 : same as IPRINT(2)=2, plus gradient vector.
  !=================================================================================
  IPRINT(1)= -1 
  IPRINT(2)= 3 

  !=================================================================================
  ! We do not wish to provide the diagonal matrices Hk0, and 
  ! therefore set DIAGCO to FALSE.
  !=================================================================================
  DIAGCO= .FALSE.
  !=================================================================================
  ! EPS     is a positive DOUBLE PRECISION variable that must be set by
  !         the user, and determines the accuracy with which the solution
  !         is to be found. The subroutine terminates when
  !
  !             ||G|| < EPS max(1,||X||),
  !
  !             where ||.|| denotes the Euclidean norm.
  !=================================================================================
  EPS = epsrel_lbfgs 
  !=================================================================================
  ! XTOL    is a  positive DOUBLE PRECISION variable that must be set by
  !         the user to an estimate of the machine precision (e.g.
  !         10**(-16) on a SUN station 3/60). The line search routine will
  !         terminate if the relative width of the interval of uncertainty
  !         is less than XTOL.
  !=================================================================================
  XTOL = tiny(1.0_dp) 
  !XTOL = 1.0D-14
  
  ICALL = 0
  !=================================================================================
  !  IFLAG   is an INTEGER variable that must be set to 0 on initial entry
  !             to the subroutine. A return with IFLAG<0 indicates an error,
  !             and IFLAG=0 indicates that the routine has terminated without
  !             detecting errors. On a return with IFLAG=1, the user must
  !             evaluate the function F and gradient G. On a return with
  !             IFLAG=2, the user must provide the diagonal matrix Hk0.
  ! 
  !             The following negative values of IFLAG, detecting an error,
  !             are possible:
  ! 
  !              IFLAG=-1  The line search routine MCSRCH failed. The
  !                        parameter INFO provides more detailed information
  !                        (see also the documentation of MCSRCH):
  !
  !                       INFO = 0  IMPROPER INPUT PARAMETERS.
  !
  !                       INFO = 2  RELATIVE WIDTH OF THE INTERVAL OF
  !                                 UNCERTAINTY IS AT MOST XTOL.
  !
  !                       INFO = 3  MORE THAN 20 FUNCTION EVALUATIONS WERE
  !                                 REQUIRED AT THE PRESENT ITERATION.
  !
  !                       INFO = 4  THE STEP IS TOO SMALL.
  !
  !                       INFO = 5  THE STEP IS TOO LARGE.
  !
  !                       INFO = 6  ROUNDING ERRORS PREVENT FURTHER PROGRESS. 
  !                                 THERE MAY NOT BE A STEP WHICH SATISFIES
  !                                 THE SUFFICIENT DECREASE AND CURVATURE
  !                                 CONDITIONS. TOLERANCES MAY BE TOO SMALL.
  !
  ! 
  !              IFLAG=-2  The i-th diagonal element of the diagonal inverse
  !                        Hessian approximation, given in DIAG, is not
  !                        positive.
  !           
  !              IFLAG=-3  Improper input parameters for LBFGS (N or M are
  !                        not positive).
  !=================================================================================
  IFLAG=0

  ! ========================================
  !  set X ( 3 *natm ) to rx , ry , rz
  ! ========================================
  do ia = 1, natm 
    X( ia )            = rx( ia ) 
    X( natm + ia )     = ry( ia ) 
    X( 2 * natm + ia ) = rz( ia ) 
  enddo  

  kl = 1
  itmax = 10000
  nrestart = 0

  !==============================================================
  ! We allow at most 10000 evaluations of F and G
  !==============================================================
  do its=1,itmax

#ifdef debug
     call print_config_sample(icall,0)
     WRITE ( stdout , '(a)') 'print before first engforce in opt'
#endif
    CALL engforce
    CALL calc_thermo
    ! one OPTFF configuration per LBFGS iteration ( function evaluation ),
    ! the converged one included
    if ( opt_traj ) CALL write_OPTFF

#ifdef debug
     call print_config_sample(icall,0)
     WRITE ( stdout , '(a)') 'print after first engforce in opt'
#endif

    ! ===============================
    !  set the gradient to fx,fy,fz
    ! ===============================
    DO ia=1 , natm
      G( ia           ) =   - fx( ia ) 
      G( natm + ia    ) =   - fy( ia ) 
      G( 2* natm + ia ) =   - fz( ia ) 
    ENDDO

    ! ====================================================
    !  F must be the energy whose gradient is G : with
    !  lreducedN u_tot is per atom while G is the total
    !  gradient (the line search failed after one config)
    ! ====================================================
    F=u_tot
    if ( lreducedN ) F = u_tot * REAL ( natm , kind = dp )

    ! ====================
    !  main call to LBFGS
    ! ====================
    ICALL=ICALL + 1
    CALL LBFGS(N,M,X,F,G,DIAGCO,DIAG,IPRINT,EPS,XTOL,W,IFLAG)
    ! ==============================================================
    !  line search failure (MCSRCH): X, F and G are those of the last
    !  evaluated point; restart LBFGS from there with an empty memory
    ! ==============================================================
    IF ( IFLAG .EQ. -1 .AND. nrestart .LT. nrestart_max ) THEN
      nrestart = nrestart + 1
      if ( ionode ) WRITE ( stdout , '(a,i2,a,i2,a)' ) &
        'line search failed : LBFGS restarted from the current point (',nrestart,'/',nrestart_max,')'
      IFLAG = 0
      CALL LBFGS(N,M,X,F,G,DIAGCO,DIAG,IPRINT,EPS,XTOL,W,IFLAG)
    ENDIF
    IF(IFLAG.LE.0) THEN 
      Eis=u_tot 
      IF(IFLAG.EQ.0) THEN
        if ( ionode ) then
          WRITE ( stdout,'(i6,2E20.8,i6)') icall , phigrad , u_tot
          WRITE ( stdout , '(a,i5,a)' ) 'minimum reached in ',icall,' iterations'
        endif
      ENDIF
      DEALLOCATE ( X , G , DIAG , W )
      RETURN 
    ENDIF
    ! ===============================================
    !  reset positions for energy/forces calculation
    ! ==============================================
    phigrad = 0.0_dp
    do ia = 1, natm  
      rx( ia )   = X ( ia )
      ry( ia )   = X ( natm + ia )
      rz( ia )   = X ( 2* natm + ia )
      phigrad = phigrad + &
      G ( ia ) * G( ia ) + G( natm + ia    ) * G( natm + ia    )  + G( 2* natm + ia ) * G( 2* natm + ia )
    enddo  

    if ( ionode .and. MOD ( icall , kl ) .eq. 0 ) then
      WRITE (stdout,'(i6,2E20.8,i6)') icall , phigrad , u_tot
      kl = nopt_print * kl
      ! ioprint condition
      ioprint = .true.
      if ( ionode ) ioprintnode = .true.
    else
      ioprint = .false.
      ioprintnode = .false.
    endif

  enddo 

  DEALLOCATE ( X  )
  DEALLOCATE ( G  )
  DEALLOCATE ( DIAG )
  DEALLOCATE ( W )

  RETURN 

END SUBROUTINE lbfgs_driver


! *********************** SUBROUTINE m1qn3_driver ******************************
!
!> \brief
!! driver routine for the optimsation algorithm m1qn3 (see m1qn3.f90)
!
! ******************************************************************************
SUBROUTINE m1qn3_driver ( icall, Eis , phigrad ,optvar_lc)

  USE control,                  ONLY :  myrank , numprocs , lreducedN
  USE config,                   ONLY :  natm , rx , ry , rz, fx ,fy ,fz , write_CONTFF, simu_cell
  USE thermodynamic,            ONLY :  u_tot , u_lj_r , calc_thermo
  USE engforce_driver,          ONLY :  engforce
  USE cell,                     ONLY :  lattice

  implicit none

  ! global
  integer          :: icall
  real(kind=dp)    :: Eis , phigrad
  character(len=3)                         :: optvar_lc

  !local
  integer                                   :: ia , n , kl 
  integer                                   :: imp , iom , imode(3) , omode , niter
  integer                                   :: nsim , iz(5) , ndz 
  integer                                   :: izs(1) , indic , reverse
  character(len=3)                          :: normtype
  real                                      :: rzs(1)
  real(kind=dp)                             :: f , dxmin , df1 , epsrel , dzs(1)
  real(kind=dp), dimension (:), allocatable :: x , g , dz

  ! external 
  external euclid , ctonbe , ctcabe , simul_rc

  ! =====================
  !   initialization
  ! =====================
  if   (optvar_lc == 'pos' ) then
    n = 3*natm
  else if (optvar_lc == 'cel' ) then
    n = 9
    CALL cel_reference
  endif

  ndz=4*n+5*(2*n+1)
  icall = 0
  kl = 1
  ALLOCATE ( x (N) )
  ALLOCATE ( g (N) )
  ALLOCATE ( dz (ndz) )


  if ( optvar_lc == 'pos' ) then
  ! ========================================
  !  set X ( 3 *natm ) to rx , ry , rz
  ! ========================================
  do ia = 1, natm
    X( ia )            = rx( ia )
    X( natm + ia )     = ry( ia )
    X( 2 * natm + ia ) = rz( ia )
  enddo
  else if (optvar_lc == 'cel' ) then
  ! ===========================================
  !  strain of the reference cell (eps = 0)
  ! ===========================================
  X ( 1:9 ) = 0.0_dp
  endif


#ifdef debug
     call print_config_sample(icall,0)
     WRITE ( stdout , '(a)') 'print before first engforce in opt'
#endif

  CALL engforce
  CALL calc_thermo

#ifdef debug
     call print_config_sample(icall,0)
     WRITE ( stdout , '(a)') 'print after first engforce in opt'
#endif

  f=u_tot
  if ( lreducedN ) f = u_tot * REAL ( natm , kind = dp )

  !CALL write_CONTFF
  !stop

  if ( optvar_lc == 'pos' ) then
  ! ===============================
  !  set the gradient to fx,fy,fz
  ! ===============================
  DO ia = 1 , natm
    G( ia           ) =  - fx( ia )
    G( natm + ia    ) =  - fy( ia )
    G( 2* natm + ia ) =  - fz( ia )
  ENDDO
  else if (optvar_lc == 'cel' ) then
  CALL cel_gradient ( X , G )
  endif



  ! =========================================================
  !  call the optimization code
  !  normtype can be 'sup' for sup-norm,
  !                  'two' for 2-norm, 
  !                  'dfn' for the norm defined by prosca
  ! =========================================================
  dxmin    = tiny(1.0_dp) 
  df1      = 1.0_dp     
  epsrel   = epsrel_m1qn3 
  niter    = 6000     
  nsim     = 6000     
!  normtype = 'dfn'       
  normtype = 'two'       
  iom      = stdout    ! io output
  imp      = 0         ! impress  no print
  imode(1) = 0         ! imode(1) = 0 DIS  
                       ! imode(1) = 1 SIS
  imode(2)=0           ! starting mode : = 0 cold start  direction -g
                       !                 = 1 warm start  direction -Wg 
  imode(3)=0           ! imode 
  reverse=1            ! reverse

  do while ( reverse .ge. 0 ) 

    icall = icall + 1

#ifdef debug_m1qn3
    print*,'call m1qn3'
#endif
    call m1qn3 (simul_rc,euclid,ctonbe,ctcabe,n,x,f,g,dxmin,df1, &
                epsrel,normtype,imp,iom,imode,omode,niter,nsim,iz, & 
                dz,ndz,reverse,indic,izs,rzs,dzs)

    if (optvar_lc == 'pos' ) then
    ! ===============================================
    !  reset positions for energy/forces calculation
    ! ==============================================
    do ia = 1, natm
      rx( ia )   = X ( ia )
      ry( ia )   = X ( natm + ia )
      rz( ia )   = X ( 2* natm + ia )
    enddo
    else if (optvar_lc == 'cel' ) then
    CALL cel_set_strain ( X )
    endif

#ifdef debug
     call print_config_sample(icall,0)
     WRITE ( stdout , '(a,i5)') 'print before in opt loop',icall
#endif
    CALL engforce
    CALL calc_thermo
    if ( opt_traj ) CALL write_OPTFF
#ifdef debug
     call print_config_sample(icall,0)
     WRITE ( stdout , '(a,i5)') 'print after in opt loop',icall
#endif

    f=u_tot
    if ( lreducedN ) f = u_tot * REAL ( natm , kind = dp )

#ifdef debug
     call print_config_sample(icall,0)
#endif

    if (optvar_lc == 'pos' ) then
    ! ===============================
    !  set the gradient to fx,fy,fz
    ! ===============================
    phigrad=0.0_dp
    DO ia=1 , natm
      G( ia           ) =  - fx( ia )
      G( natm + ia    ) =  - fy( ia )
      G( 2* natm + ia ) =  - fz( ia )
      phigrad = phigrad + &
      G ( ia ) * G( ia ) + G( natm + ia ) * G( natm + ia )  + G( 2* natm + ia ) * G( 2* natm + ia )
    ENDDO

    else if (optvar_lc == 'cel' ) then
    CALL cel_gradient ( X , G )
    phigrad=0.0_dp
    do ia = 1, 9
      phigrad = phigrad + G ( ia ) * G( ia )
    enddo

    endif

    ! write step information
    if ( ionode .and. MOD ( icall , kl ) .eq. 0 ) then
      WRITE (stdout,'(i6,4E24.16)') icall , phigrad , u_tot , simu_cell%omega, epsrel 
      kl = nopt_print * kl
      ! ioprint condition
      ioprint = .true.
      if ( ionode ) ioprintnode = .true.
    else
      ioprint = .false.
      ioprintnode = .false.
    endif

    enddo
!    goto 100
!  101 continue

  if ( ionode ) then
    WRITE ( stdout,'(i6,2E24.16)') icall , phigrad , u_tot
    WRITE ( stdout , '(a,i5,a)' ) 'minimum reached in ',icall,' iterations'
  endif
  if ( omode .ne. 0 .and. omode .ne. 1 .and. omode .ne. 6  ) then
    if ( ionode) WRITE ( stdout , '(a,i5)' ) 'm1qn3 did not properly terminate ',omode
    stop
  endif  
  if ( ionode .and. omode.eq.6 ) WRITE ( stdout , '(a,i5)' ) 'WARNING rounding errors are expected omode = 6 '

  ! final energy
  Eis=u_tot

  deallocate ( x )
  deallocate ( g )
  deallocate ( dz )
  if ( optvar_lc == 'cel' ) deallocate ( cel_rx0 , cel_ry0 , cel_rz0 )

  return

END SUBROUTINE m1qn3_driver

! *********************** SUBROUTINE cel_reference *****************************
!
!> rief
!! cell relaxation : the current cell and positions are the reference (eps = 0)
!
! ******************************************************************************
SUBROUTINE cel_reference

  USE config,                   ONLY :  natm , rx , ry , rz , simu_cell
  USE thermodynamic,            ONLY :  u_tail , ptail , pvtail

  implicit none

  allocate ( cel_rx0 ( natm ) , cel_ry0 ( natm ) , cel_rz0 ( natm ) )
  cel_A0      = simu_cell%A
  cel_omega0  = simu_cell%omega
  cel_rx0     = rx
  cel_ry0     = ry
  cel_rz0     = rz
  cel_utail0  = u_tail
  cel_ptail0  = ptail
  cel_pvtail0 = pvtail

  return

END SUBROUTINE cel_reference

! *********************** SUBROUTINE cel_set_strain ****************************
!
!> rief
!! cell relaxation : A = M A0 (lattice vectors are the columns of A), r = M r0
!! (reduced coordinates are kept) with M = 1 + eps ; Ewald k-points and the
!! long range correction of the short range potential follow the cell
!
! ******************************************************************************
SUBROUTINE cel_set_strain ( eps )

  USE config,                   ONLY :  natm , rx , ry , rz , simu_cell , rhoN
  USE cell,                     ONLY :  lattice
  USE thermodynamic,            ONLY :  u_tail , ptail , pvtail
  USE control,                  ONLY :  lcoulomb , longrange
  USE coulomb,                  ONLY :  km_coul , alphaES
  USE kspace,                   ONLY :  kpoint_sum_init

  implicit none

  real(kind=dp), intent(in) :: eps ( 9 )

  integer       :: ia , a , b
  real(kind=dp) :: M ( 3 , 3 ) , fv

  do a = 1 , 3
    do b = 1 , 3
      M ( a , b ) = eps ( 3 * ( a - 1 ) + b )
    enddo
    M ( a , a ) = M ( a , a ) + 1.0_dp
  enddo
  simu_cell%A = MATMUL ( M , cel_A0 )
  CALL lattice ( simu_cell )
  rhoN = REAL ( natm , kind = dp ) / simu_cell%omega
  do ia = 1 , natm
    rx ( ia ) = M(1,1) * cel_rx0 ( ia ) + M(1,2) * cel_ry0 ( ia ) + M(1,3) * cel_rz0 ( ia )
    ry ( ia ) = M(2,1) * cel_rx0 ( ia ) + M(2,2) * cel_ry0 ( ia ) + M(2,3) * cel_rz0 ( ia )
    rz ( ia ) = M(3,1) * cel_rx0 ( ia ) + M(3,2) * cel_ry0 ( ia ) + M(3,3) * cel_rz0 ( ia )
  enddo
  if ( lcoulomb .and. longrange .eq. 'ewald' ) CALL kpoint_sum_init ( km_coul , alphaES , quiet = .true. )
  fv = cel_omega0 / simu_cell%omega
  u_tail = cel_utail0  * fv
  ptail  = cel_ptail0  * fv * fv
  pvtail = cel_pvtail0 * fv * fv

  return

END SUBROUTINE cel_set_strain

! *********************** SUBROUTINE cel_gradient ******************************
!
!> rief
!! cell relaxation : gradient of the total energy with respect to M = 1 + eps
!! dE/deta_ab = - omega tau_ab - u_tail delta_ab for a small strain eta of the
!! current configuration (tau in GPa : pressure tensor), dE/dM = (dE/deta) M^-T
!
! ******************************************************************************
SUBROUTINE cel_gradient ( eps , g )

  USE config,                   ONLY :  simu_cell , tau
  USE constants,                ONLY :  press_unit
  USE thermodynamic,            ONLY :  u_tail

  implicit none

  real(kind=dp), intent(in)  :: eps ( 9 )
  real(kind=dp), intent(out) :: g ( 9 )

  integer       :: a , b
  real(kind=dp) :: M ( 3 , 3 ) , Minv ( 3 , 3 ) , W ( 3 , 3 ) , det

  do a = 1 , 3
    do b = 1 , 3
      M ( a , b ) = eps ( 3 * ( a - 1 ) + b )
      W ( a , b ) = - tau ( a , b ) * press_unit * simu_cell%omega
    enddo
    M ( a , a ) = M ( a , a ) + 1.0_dp
    W ( a , a ) = W ( a , a ) - u_tail
  enddo
  det = M(1,1) * ( M(2,2) * M(3,3) - M(2,3) * M(3,2) ) &
      - M(1,2) * ( M(2,1) * M(3,3) - M(2,3) * M(3,1) ) &
      + M(1,3) * ( M(2,1) * M(3,2) - M(2,2) * M(3,1) )
  Minv(1,1) =   ( M(2,2) * M(3,3) - M(2,3) * M(3,2) ) / det
  Minv(1,2) = - ( M(1,2) * M(3,3) - M(1,3) * M(3,2) ) / det
  Minv(1,3) =   ( M(1,2) * M(2,3) - M(1,3) * M(2,2) ) / det
  Minv(2,1) = - ( M(2,1) * M(3,3) - M(2,3) * M(3,1) ) / det
  Minv(2,2) =   ( M(1,1) * M(3,3) - M(1,3) * M(3,1) ) / det
  Minv(2,3) = - ( M(1,1) * M(2,3) - M(1,3) * M(2,1) ) / det
  Minv(3,1) =   ( M(2,1) * M(3,2) - M(2,2) * M(3,1) ) / det
  Minv(3,2) = - ( M(1,1) * M(3,2) - M(1,2) * M(3,1) ) / det
  Minv(3,3) =   ( M(1,1) * M(2,2) - M(1,2) * M(2,1) ) / det
  ! g_ac = sum_b W_ab Minv_cb
  W = MATMUL ( W , TRANSPOSE ( Minv ) )
  do a = 1 , 3
    do b = 1 , 3
      g ( 3 * ( a - 1 ) + b ) = W ( a , b )
    enddo
  enddo

  return

END SUBROUTINE cel_gradient

! *********************** SUBROUTINE write_OPTFF *******************************
!
!> \brief
!! write the current iterate of the minimisation to OPTFF ( opt_traj = .true. )
!! formatted FF configuration ( Cartesian, positions folded in the cell ),
!! one block per iteration, readable as a TRAJFF ( trajff_data = 'rnn' )
!
! ******************************************************************************
SUBROUTINE write_OPTFF

  USE config,                   ONLY :  system , natm , ntype , rx , ry , rz , atype , atypei , natmi , simu_cell
  USE io,                       ONLY :  kunit_OPTFF
  USE cell,                     ONLY :  periodicbc , kardir , dirkar

  implicit none

  ! local
  integer :: ia , it , i , j
  real(kind=dp), dimension (:) , allocatable :: xxx , yyy , zzz

  if ( .not. ionode ) return

  allocate ( xxx ( natm ) , yyy ( natm ) , zzz ( natm ) )
  xxx = rx
  yyy = ry
  zzz = rz
  CALL kardir     ( natm , xxx , yyy , zzz , simu_cell%B )
  CALL periodicbc ( natm , xxx , yyy , zzz )
  CALL dirkar     ( natm , xxx , yyy , zzz , simu_cell%A )

  WRITE ( kunit_OPTFF , '(i6)' ) natm
  WRITE ( kunit_OPTFF , '(a)' ) system
  do i = 1 , 3
    WRITE ( kunit_OPTFF , '(3f20.12)' ) (simu_cell%A(i,j),j=1,3)
  enddo
  WRITE ( kunit_OPTFF , '(i4)' ) ntype
  WRITE ( kunit_OPTFF , * ) ( atypei ( it ) , it = 1 , ntype )
  WRITE ( kunit_OPTFF , * ) ( natmi  ( it ) , it = 1 , ntype )
  WRITE ( kunit_OPTFF , '(a)' ) 'Cartesian'
  do ia = 1 , natm
    WRITE ( kunit_OPTFF ,'(a,3e20.12)' ) atype ( ia ) , xxx ( ia ) , yyy ( ia ) , zzz ( ia )
  enddo

  deallocate ( xxx , yyy , zzz )

  return

END SUBROUTINE write_OPTFF

END MODULE opt
! ===== fmV =====
