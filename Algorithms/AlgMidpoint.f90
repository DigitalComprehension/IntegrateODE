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
        subroutine MidpointController(t0, tf, x0, num_vars, num_steps, derivs, &
                        num_points, t, x)

                real(kind=double), intent(in) :: t0, tf, x0(:)
                integer, intent(in) :: num_vars
                integer, intent(in) :: num_steps
                procedure(dxdt), pointer :: derivs
                
                integer, intent(out) :: num_points
                real(kind=double), allocatable, intent(out) :: t(:), x(:,:)

                real(kind=double) :: t_step, x_old(num_vars), x_new(num_vars), h
                integer :: i

                t_step = t0
                x_old = x0
                h = (tf-t0) / num_steps

                num_points = num_steps + 1

                allocate(t(num_points))
                allocate(x(num_vars,num_points))

                t(1) = t0
                x(:,1) = x0
                
                do i=1,num_steps
                        call MidpointStep(t_step, x_old, x_new, h, num_vars, derivs)
                        
                        t_step = t_step + h
                        
                        t(i+1) = t_step
                        x(:,i+1) = x_new
                        x_old = x_new
                end do

        end subroutine MidpointController

        subroutine MidpointStep(t, xin, xout, h, num_vars, derivs)
                real(kind=double), intent(in) :: t, xin(:), h
                real(kind=double), intent(out) :: xout(:)
                integer, intent(in) :: num_vars
                procedure(dxdt), pointer :: derivs

                real(kind=double) :: dx1(num_vars), dx2(num_vars)

                call derivs(t, xin, dx1)
                xout = xin + (h/2)*dx1

                call derivs(t+h/2, xout, dx2)
                xout = xin + h*dx2
        end subroutine MidpointStep

end module AlgMidpoint
