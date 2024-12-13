module AlgMidpoint
        use, intrinsic :: iso_fortran_env

        implicit none

        integer, parameter :: double = selected_real_kind(real64)

        interface
                subroutine dxdt(t, x, dx)
                        import
                        real(kind=double), intent(in) :: t, x(:)
                        real(kind=double), intent(out) :: dx(:)
                end subroutine dxdt
        end interface
contains
        subroutine MidpointController(t0, tf, x0, num_vars, rtol, atol, &
                        derivs, num_points, t, x)

                real(kind=double), intent(in) :: t0, tf, x0(:)
                integer, intent(in) :: num_vars
                real(kind=double), intent(in) :: rtol, atol
                procedure(dxdt), pointer :: derivs
                
                integer, intent(out) :: num_points
                real(kind=double), allocatable, intent(out) :: t(:), x(:,:)

                real(kind=double) :: t_step, x_old(num_vars)
                real(kind=double) :: x_new(num_vars), x_embed(num_vars)
                real(kind=double) :: h, h_new, errscale(num_vars), error
                integer :: i, out_size, alloc_result

                integer, parameter :: INIT_ALLOC = 16
                real(kind=double), parameter :: SAFETY_FACTOR = 0.9

                t_step = t0
                x_old = x0
                h = tf-t0

                num_points = 1

                allocate(t(INIT_ALLOC))
                allocate(x(num_vars, INIT_ALLOC))

                out_size = INIT_ALLOC

                t(1) = t0
                x(:,1) = x0
                
                do while (t_step < tf)
                        do
                                call MidpointStep(t_step, x_old, x_new, &
                                        x_embed, h, num_vars, derivs)
                        
                                errscale = rtol * max(x_old, x_new) + atol
                        
                                error = 0
                                do i = 1,num_vars
                                        error = error + ((x_new(i)-x_embed(i)) &
                                                / errscale(i))**2
                                end do
                                error = sqrt(error/num_vars)

                                if (error <= 1) exit

                                ! Step rejected, resize h
                                h_new = h * SAFETY_FACTOR * min(max(sqrt(1/error), 0.2), 1.0)
                                if (t_step + h_new == t_step) then
                                        write(error_unit,*) "Effectively zero step size"
                                        write(error_unit,*) "Try lowering tolerance"

                                        ! Maybe force a larger step instead of
                                        ! aborting the procedure here?
                                        return
                                end if

                                h = h_new
                        end do

                        ! Step accepted, add to output
                        num_points = num_points + 1

                        ! Check if we need more space
                        if (num_points > out_size) then
                                call ResizeOutput(t, x, num_vars, out_size, &
                                        alloc_result)

                                if (alloc_result == -1) then
                                        ! Allocation failure has occured
                                        ! User can still keep successful steps
                                        num_points = num_points - 1
                                        return
                                end if
                        end if

                        t_step = t_step + h

                        t(num_points) = t_step
                        x(:,num_points) = x_new
                        x_old = x_new

                        ! Resize h for next step
                        h_new = h * SAFETY_FACTOR * min(max(sqrt(1/error), 0.2), 2.0)
                        if (t_step + h_new > tf) then
                                h_new = tf - t_step
                        else if (t_step + h_new == t_step) then
                                write(error_unit,*) "Effectively zero step size"
                                write(error_unit,*) "Try lowering tolerance"

                                ! Maybe force a larger step instead of
                                ! aborting the procedure here?
                                return
                        end if

                        h = h_new
                end do

        end subroutine MidpointController

        subroutine MidpointStep(t, xin, xout, xout_embed, h, num_vars, derivs)
                real(kind=double), intent(in) :: t, xin(:), h
                real(kind=double), intent(out) :: xout(:), xout_embed(:)
                integer, intent(in) :: num_vars
                procedure(dxdt), pointer :: derivs

                real(kind=double) :: dx1(num_vars), dx2(num_vars)

                call derivs(t, xin, dx1)
                xout = xin + (h/2)*dx1
                xout_embed = xin + h*dx1

                call derivs(t+h/2, xout, dx2)
                xout = xin + h*dx2
        end subroutine MidpointStep

        subroutine ResizeOutput(t, x, num_vars, out_size, alloc_result)
                ! Allocation routine for when more space is needed to store
                ! steps. Attempts to double the size of t() and x(). Upon
                ! success the new memory is usable. If allocation fails, a
                ! message is output to stderr and alloc_result is set to -1
                ! so the controller routine can abort.

                real(kind=double), allocatable, intent(inout) :: t(:), x(:,:)
                integer, intent(in) :: num_vars
                integer, intent(inout) :: out_size
                integer, intent(out) :: alloc_result
                ! Signal to the parent routine for allocation success or
                ! failure. Upon success alloc_result is set to 0, upon failure
                ! it is set to -1.
                
                real(kind=double), allocatable :: tmp_t(:), tmp_x(:,:)
                integer :: i, alloc_stat1, alloc_stat2

                alloc_stat1 = 0
                alloc_stat2 = 0

                allocate(tmp_t(out_size*2), stat=alloc_stat1)

                allocate(tmp_x(num_vars, out_size*2), &
                        stat=alloc_stat2)

                if (alloc_stat1/=0 .or. alloc_stat2/=0) then
                        ! Allocation failure
                        write(error_unit,*) "Out of memory!"
                        write(error_unit,*) "Aborting integration"

                        alloc_result = -1

                        if (alloc_stat2 /= 0) deallocate(tmp_t)

                        return
                end if

                ! Allocation success
                alloc_result = 0

                ! Transfer data to new allocation
                tmp_t(1:out_size) = t(1:out_size)
                do i = 1,num_vars
                        tmp_x(i,1:out_size) = x(i,1:out_size)
                end do

                call move_alloc(tmp_t, t)
                call move_alloc(tmp_x, x)

                out_size = out_size * 2
        end subroutine ResizeOutput

end module AlgMidpoint
