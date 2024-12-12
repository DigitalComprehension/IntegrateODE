module AlgBogackiShampine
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
        subroutine BogackiShampineController(t0, tf, x0, num_vars, rtol, atol, &
                        derivs, num_points, t, x)

                real(kind=double), intent(in) :: t0, tf, x0(:)
                integer, intent(in) :: num_vars
                real(kind=double), intent(in) :: rtol, atol
                procedure(dxdt), pointer :: derivs
                
                integer, intent(out) :: num_points
                real(kind=double), allocatable, intent(out) :: t(:), x(:,:)

                real(kind=double) :: t_step, x_old(num_vars)
                real(kind=double) :: x_new(num_vars), x_embed(num_vars)
                real(kind=double) :: dx1(num_vars)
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
                
                call derivs(t_step, x_old, dx1)
                
                do while (t_step < tf)
                        do
                                call BogackiShampineStep(t_step, x_old, dx1, &
                                        x_new, x_embed, dx1, h, num_vars, derivs)

                                errscale = rtol * max(x_old, x_new) + atol

                                error = 0
                                do i = 1,num_vars
                                        error = error + ((x_new(i)-x_embed(i)) &
                                                / errscale(i))**2
                                end do
                                error = sqrt(error/num_vars)

                                if (error <= 1) exit

                                ! Step rejected, resize h
                                h_new = h * (1/error)**(1.0/3.0) * SAFETY_FACTOR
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

        end subroutine BogackiShampineController

        subroutine BogackiShampineStep(t, xin, dx1, xout, x_embed, dx4, h, &
                        num_vars, derivs)
                real(kind=double), intent(in) :: t, xin(:), dx1(:), h
                real(kind=double), intent(out) :: xout(:), x_embed(:), dx4(:)
                integer, intent(in) :: num_vars
                procedure(dxdt), pointer :: derivs

                real(kind=double) :: dx2(num_vars), dx3(num_vars)

                xout = xin + (h/2)*dx1

                call derivs(t+h/2, xout, dx2)
                xout = xin + (3*h/4)*dx2

                call derivs(t+3*h/4, xout, dx3)
                xout = xin + (2*h/9)*dx1 + (h/3)*dx2 + (4*h/9)*dx3

                call derivs(t+h, xout, dx4)
                x_embed = xin + (7*h/24)*dx1 + (h/4)*dx2 + (h/3)*dx3 + (h/8)*dx4
        end subroutine BogackiShampineStep

end module AlgBogackiShampine
