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

MODULE vacf 

! ==============================================================================================================
! note the commented statements are related to the convential scheme to compute mean square displacement 
! maybe add a tag in vacftag for that ... but it is really less efficient than the n-order scheme in msd.f90 
! removed 27/06/11
! ===============================================================================================================
! well I do not understand what the code is doing ;)
! tmax , t0max, tdifmax ????????????????? 
! ===============================================================================================================

  USE constants, ONLY : dp
  implicit none

  integer, PARAMETER  :: tmax=10000, t0max=10000 
  integer             :: it0  
  real(kind=dp)    :: tdifmax

  integer             :: tvacf , t0 
  integer             :: ntdif         !< number of lags ( 0 .. tdifmax / dtime )
  real(kind=dp)    :: dtime 

  integer , dimension (:) , allocatable :: ttv0                           ! t0max
  integer , dimension (:) , allocatable :: nvacf                          ! tmax
  real(kind=dp) , dimension (:)   , allocatable :: vacff               ! tmax 
  real(kind=dp) , dimension (:,:) , allocatable :: vxt0 , vyt0 , vzt0  ! natm , t0max
!  integer :: nprop
!  logical :: lvacf

CONTAINS


! *********************** SUBROUTINE vacf_init *********************************
!
! init vacf calc
!
! ******************************************************************************
SUBROUTINE vacf_init

  USE control,          ONLY :  lvacf
  USE io,  ONLY :  stdin , stdout , ionode

  implicit none

  ! local
  integer            :: ioerr
  character(len=132) :: filename

  namelist /vacftag/   it0     ,  &
                       tdifmax 

  if ( .not. lvacf ) return

  CALL vacf_default_tag
  
  ! ============================
  ! reads vacftag tags
  ! ============================
  CALL getarg (1,filename)
  OPEN ( stdin , file = filename)
  READ ( stdin , vacftag,iostat=ioerr)
  if ( ioerr .lt. 0 )  then
   io_node WRITE ( stdout, '(a)') 'ERROR reading input_file : vacftag section is absent'
   STOP
  elseif ( ioerr .gt. 0 )  then
   io_node WRITE ( stdout, '(a,i8)') 'ERROR reading input_file : vacftag wrong tag'
   STOP
  endif

  CLOSE ( stdin )

  CALL vacf_check_tag

  CALL vacf_print_info(stdout)

  return 
 
END SUBROUTINE vacf_init


! *********************** SUBROUTINE vacf_default_tag **************************
!
! set default values to vacf tag
!
! ******************************************************************************
SUBROUTINE vacf_default_tag

  implicit none

  tdifmax = 100.0_dp
  it0     = 1

  return 
 
END SUBROUTINE vacf_default_tag

! ******************************************************************************
SUBROUTINE vacf_check_tag

  USE constants,        ONLY :  time_unit

  implicit none

  ! tdifmax is given in ps
  tdifmax = tdifmax * time_unit
  if ( it0 .lt. 1 ) it0 = 1

  return 

END SUBROUTINE vacf_check_tag


! *********************** SUBROUTINE vacf_print_info ***************************
!
! print info to outputs (stdout)
!
! ******************************************************************************
SUBROUTINE vacf_print_info(kunit)

  USE io,  ONLY :  ionode 

  USE constants,        ONLY :  time_unit
  implicit none

  ! local
  integer :: kunit

  if ( ionode ) then
         blankline(kunit)
         WRITE ( kunit ,'(a)')           'velocity auto-correlation function   : '
         WRITE ( kunit ,'(a,f10.4)')     'tdifmax (ps)                         = ',tdifmax/time_unit
         WRITE ( kunit ,'(a,i5)')        'it0                                  = ',it0
         WRITE ( kunit ,'(a)')           'output file                          : VACFFF'
  endif

  return 
 
END SUBROUTINE vacf_print_info

! *********************** SUBROUTINE vacf_alloc ********************************
! 
! allocate principal arrays for vacf
! 
! ******************************************************************************
SUBROUTINE vacf_alloc

  USE control,          ONLY :  lvacf
  USE md,               ONLY :  dt , npropr
  USE config,           ONLY :  natm

  implicit none

  ! local
  integer :: i

  if ( .not. lvacf ) return

  allocate (    vxt0 ( natm , t0max ) , vyt0 ( natm , t0max ) , vzt0 ( natm , t0max ) )
  allocate (    ttv0 ( t0max ) )                    
  allocate (   vacff ( tmax  ) )
  allocate (   nvacf ( tmax  ) )

  t0 = 0
  tvacf = 0
  dtime = npropr * dt 
  ntdif = FLOOR ( tdifmax / dtime + 1.0e-9_dp ) + 1
  do i = 1, tmax
    nvacf(i) = 0
    vacff(i) = 0
  enddo 

  return 
 
END SUBROUTINE vacf_alloc

! *********************** SUBROUTINE vacf_dealloc ******************************
! 
! deallocate principal arrays for vacf
! 
! ******************************************************************************
SUBROUTINE vacf_dealloc

  USE control,          ONLY :  lvacf

  implicit none

  if ( .not. lvacf ) return 
 
  deallocate (   vacff ) 
  deallocate (   nvacf )
  deallocate (    ttv0 )                    
  deallocate (    vxt0 , vyt0 , vzt0 )

  return 
 
END SUBROUTINE vacf_dealloc

! *********************** SUBROUTINE vacf_main *********************************
!
! adapted from Frenkel and Smit :
!
! velocity autocorrelation function
!
! ******************************************************************************
SUBROUTINE vacf_main 

  USE config,           ONLY :  natm , rx , ry , rz , vx , vy , vz 
  USE md,               ONLY :  dt
  USE io,               ONLY :  kunit_VACFFF
  USE constants,        ONLY :  pi
  USE time,             ONLY :  vacftimetot
  USE mpimdff

  implicit none 
  
  !INCLUDE 'mpif.h'

  ! local
  integer :: ia , dtt , t , ttel , ierr
  ! timeinfo
  real(kind=dp) :: ttt1 , ttt2 

#ifdef MPI
  ttt1 = MPI_WTIME(ierr)
#endif

  tvacf = tvacf + 1
  ! ===============================================
  ! sample velocity auto correlation function and
  ! mean square displacement
  ! ===============================================
  if ( mod ( tvacf , it0 ) .eq. 0 ) then 
  ! ============
  !  new t=0
  ! ============
    t0 = t0 + 1
    ttel = mod ( t0 - 1 , t0max ) + 1
    ttv0 ( ttel ) = tvacf
    do ia = 1 , natm 
      vxt0 ( ia , ttel ) = vx ( ia )
      vyt0 ( ia , ttel ) = vy ( ia )
      vzt0 ( ia , ttel ) = vz ( ia )
    enddo 
  endif 
  do t = 1, MIN ( t0 , t0max )
    dtt = tvacf - ttv0( t ) + 1
    ! dtt = lag + 1 , lags 0 .. tdifmax / dtime
    if ( dtt .lt. tmax .and. dtt .le. ntdif ) then 
      nvacf ( dtt ) = nvacf ( dtt ) + 1
      do ia = 1 , natm 
        vacff ( dtt ) = vacff ( dtt ) + &
        vx ( ia ) * vxt0 ( ia , t ) + vy ( ia ) * vyt0 ( ia , t ) + vz ( ia ) * vzt0 ( ia , t )
      enddo 
    endif 
  enddo 
 
#ifdef MPI
  ttt2 = MPI_WTIME(ierr)
  vacftimetot = vacftimetot + ( ttt2 - ttt1 )
#endif

  return

END SUBROUTINE vacf_main

! *********************** SUBROUTINE vacf_write ********************************
!
! write vacf and fourier transform = > dos
!
! ******************************************************************************
SUBROUTINE vacf_write_output

  USE config,   ONLY :  natm 
  USE io,       ONLY :  ionode , stdout , kunit_VACFFF  
  USE constants,ONLY :  time_unit
  USE time,     ONLY :  vacftimetot2
  USE mpimdff

  implicit none

  ! local
  integer :: i , ierr
  real(kind=dp) :: z , z0 , zprev , dif , dtps , tlast
  real(kind=dp) :: ttt1 , ttt2

#ifdef MPI
  ttt1 = MPI_WTIME(ierr)
#endif

  ! ===========================================================================
  !  VACFFF : t (ps)  Z(t) = <v(0).v(t)> (A^2/ps^2)  Z(t)/Z(0)  D(t) (A^2/ps)
  !  with D(t) = 1/3 int_0^t Z (trapezoidal rule) : D is the plateau of D(t)
  !  ( before : time and Z in internal units, a 1/t column and an FFT of the
  !    whole zero-padded array written against the time axis )
  ! ===========================================================================
  if ( ionode .and. tvacf .ne. 0 ) then 
    OPEN ( UNIT = kunit_VACFFF , FILE = 'VACFFF' ) 
    WRITE ( kunit_VACFFF , '(a)' ) '# t(ps)  Z(t)=<v(0).v(t)>(A^2/ps^2)  Z(t)/Z(0)  D(t)=1/3*int_0^t Z (A^2/ps)'
    dtps  = dtime / time_unit
    z0    = 0.0_dp
    zprev = 0.0_dp
    dif   = 0.0_dp
    tlast = 0.0_dp
    do i = 1 , tmax
      if ( nvacf ( i ) .eq. 0 ) exit
      z = vacff ( i ) / ( REAL ( natm , kind = dp ) * REAL ( nvacf ( i ) , kind = dp ) ) * time_unit * time_unit
      if ( i .eq. 1 ) then
        z0 = z
      else
        dif = dif + 0.5_dp * ( zprev + z ) * dtps / 3.0_dp
      endif
      zprev = z
      tlast = REAL ( i - 1 , kind = dp ) * dtps
      WRITE ( kunit_VACFFF , '(4e16.8)' ) tlast , z , z / z0 , dif
    enddo 
    CLOSE (kunit_VACFFF)
    blankline(stdout)
    WRITE ( stdout , '(a)' )          'velocity auto-correlation function : VACFFF'
    WRITE ( stdout , '(a,i8)' )       '   number of samples        : ', tvacf
    WRITE ( stdout , '(a,i8)' )       '   number of time origins   : ', t0
    WRITE ( stdout , '(a,f8.5,a)' )   '   time between samples     : ', dtps , ' ps'
    WRITE ( stdout , '(a,f8.5,a)' )   '   time between origins     : ', dtps * it0 , ' ps'
    WRITE ( stdout , '(a,f8.3,a,e12.5,a,e12.5,a)' ) '   diffusion coef. D(t=',tlast,' ps) = ',dif,' A^2/ps = ',dif*1.0e-4_dp,' cm^2/s'
  endif 

#ifdef MPI
  ttt2 = MPI_WTIME(ierr)
  vacftimetot2 = vacftimetot2 + ( ttt2 - ttt1 )
#endif

  RETURN

END SUBROUTINE vacf_write_output


END MODULE vacf 
! ===== fmV =====
