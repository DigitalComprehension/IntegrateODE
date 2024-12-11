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
                real(kind=double), allocatable :: tmp_t(:), tmp_x(:,:)
                integer :: i, out_size, alloc_stat1, alloc_stat2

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
                                h_new = h * sqrt(1/error) * SAFETY_FACTOR
                                if (t_step + h_new == t_step) then
                                        write(*,*) "Effectively zero step size"
                                        write(*,*) "Try lowering tolerance"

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
                                ! Allocation routine
                                alloc_stat1 = 0
                                alloc_stat2 = 0

                                allocate(tmp_t(out_size*2), stat=alloc_stat1)

                                allocate(tmp_x(num_vars, out_size*2), &
                                        stat=alloc_stat2)

                                ! Check for allocation failure
                                if (alloc_stat1/=0 .or. alloc_stat2/=0) then
                                        write(*,*) "Out of memory!"
                                        write(*,*) "Aborting integration"

                                        if (alloc_stat2 /= 0) deallocate(tmp_t)

                                        ! User can still keep successful steps
                                        num_points = num_points - 1

                                        return
                                end if

                                ! Transfer data to new allocation
                                tmp_t(1:out_size) = t(1:out_size)
                                do i = 1,num_vars
                                        tmp_x(i,1:out_size) = x(i,1:out_size)
                                end do

                                call move_alloc(tmp_t, t)
                                call move_alloc(tmp_x, x)

                                out_size = out_size * 2
                        end if

                        t_step = t_step + h

                        t(num_points) = t_step
                        x(:,num_points) = x_new
                        x_old = x_new

                        ! Resize h for next step
                        h_new = h * sqrt(1/error) * SAFETY_FACTOR
                        if (t_step + h_new > tf) then
                                h_new = tf - t_step
                        else if (t_step + h_new == t_step) then
                                write(*,*) "Effectively zero step size"
                                write(*,*) "Try lowering tolerance"
                                write(*,*) "Forcing larger step..."
                                cycle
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

end module AlgMidpoint
