module mpi_timing_mod
   use, intrinsic :: iso_fortran_env, only: dp => real64
   use mpi
   implicit none
   
   private
   public :: timer_type
   
   type :: timer_type
      real(dp) :: start_time = 0.0_dp
      real(dp) :: total_time = 0.0_dp
      integer  :: ncalls = 0
      character(len=64) :: name = ""
      logical  :: running = .false.
   contains
      procedure :: start => timer_start
      procedure :: stop => timer_stop
      procedure :: reset => timer_reset
      procedure :: report => timer_report
   end type timer_type
   
contains
   
   subroutine timer_start(this, name)
      class(timer_type), intent(inout) :: this
      character(len=*), optional, intent(in) :: name
      
      if (present(name)) this%name = name
      if (this%running) then
         print *, "Warning: Timer already running for ", trim(this%name)
         return
      end if
      
      this%start_time = MPI_Wtime()
      this%running = .true.
   end subroutine timer_start
   
   subroutine timer_stop(this)
      class(timer_type), intent(inout) :: this
      real(dp) :: end_time
      
      if (.not. this%running) then
         print *, "Warning: Timer not running for ", trim(this%name)
         return
      end if
      
      end_time = MPI_Wtime()
      this%total_time = this%total_time + (end_time - this%start_time)
      this%ncalls = this%ncalls + 1
      this%running = .false.
   end subroutine timer_stop
   
   subroutine timer_reset(this)
      class(timer_type), intent(inout) :: this
      
      this%start_time = 0.0_dp
      this%total_time = 0.0_dp
      this%ncalls = 0
      this%running = .false.
   end subroutine timer_reset
   
   subroutine timer_report(this, comm, rank)
      class(timer_type), intent(in) :: this
      integer, intent(in) :: comm, rank
      real(dp) :: max_time, min_time, avg_time
      integer :: ierr, nprocs
      
      call MPI_Comm_size(comm, nprocs, ierr)
      call MPI_Reduce(this%total_time, max_time, 1, MPI_DOUBLE_PRECISION, MPI_MAX, 0, comm, ierr)
      call MPI_Reduce(this%total_time, min_time, 1, MPI_DOUBLE_PRECISION, MPI_MIN, 0, comm, ierr)
      call MPI_Reduce(this%total_time, avg_time, 1, MPI_DOUBLE_PRECISION, MPI_SUM, 0, comm, ierr)
      
      if (rank == 0) then
         avg_time = avg_time / real(nprocs, dp)
         write(*,'(a,a)') 'Timer: ', trim(this%name)
         write(*,'(a,i0)') '  Calls: ', this%ncalls
         write(*,'(a,f12.6,a)') '  Max time: ', max_time, ' s'
         write(*,'(a,f12.6,a)') '  Min time: ', min_time, ' s'
         write(*,'(a,f12.6,a)') '  Avg time: ', avg_time, ' s'
         if (this%ncalls > 0) then
            write(*,'(a,f12.6,a)') '  Avg per call: ', avg_time/real(this%ncalls,dp), ' s'
         end if
      end if
   end subroutine timer_report
   
end module mpi_timing_mod
