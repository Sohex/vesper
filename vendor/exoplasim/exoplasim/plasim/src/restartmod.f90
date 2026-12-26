      module restartmod ! Modified by the Vesper project, 2026-08-21 to 2026-08-25; see git history. GPL-2.0-or-later.
!     THE RECORD LIMIT, and it is DERIVED rather than guessed. `restart_ini`
!     stops the model when a restart file holds nresdim records, so this has to
!     exceed the number of distinct names the model can emit -- which
!     `restart_schema.inventory_from_source` counts off the call sites, and
!     `check_policy_covers_source` holds this constant against. It was 200
!     against 215 emittable names before the ecological stream was added, so a
!     configuration that wrote enough of the optional records already could not
!     be continued; the symptom is 'Too many variables in restart file' at the
!     START of the second segment, after the first has finished and written a
!     file that looks complete. Kept well clear of the count rather than at it:
!     yresnam is 16 bytes per slot per thread, so the headroom costs kilobytes.
      integer, parameter :: nresdim  = 512     ! Max number of records
      integer, parameter :: nreaunit =  33     ! FORTRAN unit for reading
      integer, parameter :: nwriunit =  34     ! FORTRAN unit for writing
      integer, parameter :: nud      =   6     ! FORTRAN unit for diagnostics
      integer            :: nexcheck =   1     ! Extended checks
      integer            :: nresnum  =   0     ! Actual number of records
      integer            :: nlastrec =   0     ! Last read record
      character (len=16) :: yresnam(nresdim)   ! Array of record names
      logical            :: ldebrm   = .false. ! Print debug info

!     Threads instead of ranks: a thread owns what a rank owned.
!     Inert without -fopenmp, so the MPI and serial builds are unchanged.
!$omp threadprivate(ldebrm,nexcheck,nlastrec,nresnum,yresnam)

      end module restartmod

!     ======================
!     SUBROUTINE RESTART_INI
!     ======================

      subroutine restart_ini(lrestart,yrfile)
      use restartmod

      logical :: lrestart
      character (len=*)  :: yrfile
      character (len=16) :: yn ! variable name

      inquire(file=yrfile,exist=lrestart)
      if (lrestart) then
         open(nreaunit,file=yrfile,form='unformatted')
         do
            read (nreaunit,IOSTAT=iostat) yn
            if (iostat /= 0) exit
            nresnum = nresnum + 1
            yresnam(nresnum) = yn
            read (nreaunit,IOSTAT=iostat)
            if (iostat /= 0) exit
            if (nresnum >= nresdim) then
               write(nud,*)'Too many variables in restart file'
               write(nud,*)'Increase dimension NRESDIM in module restartmod'
               write(nud,*)'*** Error Stop ***'
               stop
            endif
         enddo
   
         write(nud,'(a,i4,3a/)') 'Found ',nresnum, &
               ' variables in file <',trim(yrfile),'>'
         do j = 1 , nresnum
            write(nud,'(i4," : ",a)') j,yresnam(j)
         enddo
         nlastrec = nresnum
      endif ! (lrestart)

!     file must be left open for further access

      return
      end subroutine restart_ini     


!     ==========================
!     SUBROUTINE RESTART_PREPARE
!     ==========================

      subroutine restart_prepare(ywfile)
      use restartmod

      character (len=*) :: ywfile

      open(nwriunit,file=ywfile,form='unformatted')

      return
      end subroutine restart_prepare


!     =======================
!     SUBROUTINE RESTART_STOP
!     =======================

      subroutine restart_stop
      use restartmod

      close (nreaunit)
      close (nwriunit)

      return
      end subroutine restart_stop


!     ==============================
!     SUBROUTINE GET_RESTART_INTEGER
!     ==============================

      subroutine get_restart_integer(yn,kv)
      use restartmod

      character (len=*) :: yn
      integer :: kv

      do j = 1 , nresnum
         if (trim(yn) == trim(yresnam(j))) then
            call reseek(yn,j)
            read (nreaunit) kv
            nlastrec = nlastrec + 1
            return
         endif
      enddo
      if (nexcheck == 1) then
         write(nud,*)'*** Error in get_restart_integer ***'
         write(nud,*)'Requested integer {',yn,'} was not found'
         stop
      endif
      return
      end subroutine get_restart_integer

!     ==============================
!     SUBROUTINE GET_RESTART_REAL
!     ==============================

      subroutine get_restart_real(yn,kv)
      use restartmod

      character (len=*) :: yn
      real :: kv

      do j = 1 , nresnum
         if (trim(yn) == trim(yresnam(j))) then
            call reseek(yn,j)
            read (nreaunit) kv
            nlastrec = nlastrec + 1
            return
         endif
      enddo
      if (nexcheck == 1) then
         write(nud,*)'*** Error in get_restart_real ***'
         write(nud,*)'Requested real {',yn,'} was not found'
         stop
      endif
      return
      end subroutine get_restart_real

!     ============================
!     SUBROUTINE GET_RESTART_ARRAY
!     ============================

      subroutine get_restart_array(yn,pa,k1,k2,k3)
      use restartmod

      character (len=*) :: yn
      real :: pa(k2,k3)

      do j = 1 , nresnum
         if (trim(yn) == trim(yresnam(j))) then
            call reseek(yn,j)
            read (nreaunit) pa(1:k1,:)
            nlastrec = nlastrec + 1
            return
         endif
      enddo
      if (nexcheck == 1) then
         write(nud,*)'*** Error in get_restart_array ***'
         write(nud,*)'Requested array {',yn,'} was not found'
         stop
      endif
      return
      end subroutine get_restart_array


!     ============================
!     SUBROUTINE HAS_RESTART_ARRAY
!     ============================

!     DOES THE FILE CARRY THIS RECORD? world-onw8.
!
!     The `get_restart_*` readers above leave their argument ALONE when the
!     name is absent and nexcheck is 0, which reads like a caller can pre-set a
!     sentinel and test it afterwards. For a scalar on NROOT that holds. For a
!     gridpoint field it does not: `mpgetgp` reads into a buffer of its own and
!     scatters that buffer into the caller's array whatever happened, so a
!     sentinel written into the caller's array is destroyed by the very call
!     that was supposed to leave it alone. The caller has to be TOLD, and this
!     is what tells it. `mpgetgp_found` is the collective wrapper.
!
!     Scans the same `yresnam(1:nresnum)` the readers scan and reads nothing,
!     so it is safe under any nexcheck. Both are threadprivate and only NROOT
!     has opened the restart, so call this on NROOT and broadcast the answer.

      subroutine has_restart_array(yn,kfound)
      use restartmod

      character (len=*) :: yn
      integer :: kfound

      kfound = 0
      do j = 1 , nresnum
         if (trim(yn) == trim(yresnam(j))) then
            kfound = 1
            return
         endif
      enddo
      return
      end subroutine has_restart_array


!     ===========================
!     SUBROUTINE GET_RESTART_SEED
!     ===========================

      subroutine get_restart_seed(yn,ka,n)
      use restartmod

      character (len=*) :: yn
      integer :: ka(n)

      do j = 1 , nresnum
         if (trim(yn) == trim(yresnam(j))) then
            call reseek(yn,j)
            read (nreaunit) ka(:)
            nlastrec = nlastrec + 1
            return
         endif
      enddo
      if (nexcheck == 1) then
         write(nud,*)'*** Error in get_restart_array ***'
         write(nud,*)'Requested array {',yn,'} was not found'
         stop
      endif
      return
      end subroutine get_restart_seed


!     ==============================
!     SUBROUTINE PUT_RESTART_INTEGER
!     ==============================

      subroutine put_restart_integer(yn,kv)
      use restartmod

      character (len=*)  :: yn
      character (len=16) :: yy
      integer :: kv

      yy = yn
      write (nwriunit) yy
      write (nwriunit) kv
      return
      end subroutine put_restart_integer

!     ==============================
!     SUBROUTINE PUT_RESTART_REAL
!     ==============================

      subroutine put_restart_real(yn,kv)
      use restartmod

      character (len=*)  :: yn
      character (len=16) :: yy
      real :: kv

      yy = yn
      write (nwriunit) yy
      write (nwriunit) kv
      return
      end subroutine put_restart_real


!     ============================
!     SUBROUTINE PUT_RESTART_ARRAY
!     ============================

      subroutine put_restart_array(yn,pa,k1,k2,k3)
      use restartmod

      character (len=*)  :: yn
      character (len=16) :: yy
      integer :: k1,k2,k3
      real :: pa(k2,k3)

      yy = yn
      write (nwriunit) yy
      write (nwriunit) pa(1:k1,1:k3)
      return
      end subroutine put_restart_array


!     ===========================
!     SUBROUTINE PUT_RESTART_SEED
!     ===========================

      subroutine put_restart_seed(yn,ka,n)
      use restartmod

      character (len=*)  :: yn
      character (len=16) :: yy
      integer :: n
      integer :: ka(n)

      yy = yn
      write (nwriunit) yy
      write (nwriunit) ka(:)
      return
      end subroutine put_restart_seed


!     =================
!     SUBROUTINE RESEEK
!     =================

      subroutine reseek(yn,k)
      use restartmod

      character (len=*)  :: yn
      character (len=16) :: yy

      if (ldebrm) write(nud,*) 'Pos:',nlastrec,'   Want:',k
      if (k <= nlastrec) then
         if (ldebrm) write(nud,*) 'Rewinding'
         rewind nreaunit
         nlastrec = 0
      endif

      do
         read (nreaunit,iostat=iostat) yy
         if (iostat /= 0) exit
         if (trim(yn) == trim(yy)) return ! success
         read (nreaunit,iostat=iostat)    ! skip data
         if (iostat /= 0) exit
         nlastrec = nlastrec + 1
      enddo
      write(nud,*) 'Variable <',trim(yn),'> not in restart file'
      return
      end

