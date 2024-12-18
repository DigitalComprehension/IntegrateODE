! Implementation of the seven-stage fifth order with embedded fourth order
! Dormand-Prince method.
!
! This algorithm has the First Same As Last property, meaning the derivative at
! the end of the interval is the same as the derivative at the start of the
! next interval. This reduces the number of function evaulations to six per
! step instead of seven.

module AlgDormandPrince
        use, intrinsic :: iso_fortran_env

        implicit none

        integer, parameter :: double = selected_real_kind(real64)

        ! Interface which describes the form of the user supplied subroutine
        ! which is given through derivs. Given a point (t,x) in the state space
        ! the function returns dx, the derivative of each dependant variable.
        interface
                subroutine dxdt(t, x, dx)
                        import
                        real(kind=double), intent(in) :: t, x(:)
                        real(kind=double), intent(out) :: dx(:)
                end subroutine dxdt
        end interface
contains
        subroutine DormandPrinceController(t0, tf, x0, num_vars, rtol, atol, &
                        derivs, num_points, t, x)

                ! User's Parameters:
                real(kind=double), intent(in) :: t0, tf, x0(:)
                ! Interval of integration [t0 tf], initial values x0
                integer, intent(in) :: num_vars
                ! Number of dependant variables in system
                real(kind=double), intent(in) :: rtol, atol
                ! Relative and absolute tolerances
                procedure(dxdt), pointer :: derivs
                ! Subroutine which returns the derivative at a given point.
                
                ! Output
                integer, intent(out) :: num_points
                ! Initial point + number of accepted steps
                real(kind=double), allocatable, intent(out) :: t(:), x(:,:)

                real(kind=double) :: t_step, x_old(num_vars)
                ! t and x values for the start of the current step
                real(kind=double) :: x_new(num_vars), x_embed(num_vars)
                ! Outputs of step routine, x_new is the actual calculated point
                ! and x_embed is the lower order method's output which is used
                ! for error approximation.
                real(kind=double) :: dx_first(num_vars), dx_last(num_vars)
                ! Values of derivative at beginning and end of current step
                ! interval. The derivative at the end of the interval is the
                ! same as the beginning of the next interval upon a successful
                ! step, so this value is preserved accross calls to the
                ! stepping routine for efficiency.
                real(kind=double) :: h, h_new, errscale(num_vars), error
                ! Parameters used in adaptive step sizing.
                ! h -> Current step size
                ! h_new -> Size of next step
                ! errscale -> Error with respect to each dependant variable,
                !       scaled using tolerances
                ! error -> approximate error of the current step.
                integer :: i, out_size, alloc_result
                ! Output routine parameters.
                ! i -> A generic iterator
                ! out_size -> Current allocated memory for output
                ! alloc_result -> Success or failure of allocation routine

                ! Constants and parameters
                integer, parameter :: INIT_ALLOC = 16
                ! Size of initial allocation of output
                real(kind=double), parameter :: SAFETY_FACTOR = 0.9
                ! Factor used in adaptive step size calculation to ensure
                ! the next step is likely to be accepted.
                real(kind=double), parameter :: MAX_RATIO = 2.0, MIN_RATIO = 0.2
                ! Maximum and minimum factor by which the stepsize can grow or
                ! shrink in a single step.

                ! Initialize to initial values t0 and x0
                t_step = t0
                x_old = x0

                ! Initial step size
                h = tf-t0

                ! Initial allocation for output
                allocate(t(INIT_ALLOC))
                allocate(x(num_vars, INIT_ALLOC))
                
                out_size = INIT_ALLOC
                
                ! Add the initial point to output
                num_points = 1

                t(1) = t0
                x(:,1) = x0
                
                ! Stepper routine does not contain initial evaluation because
                ! of FSAL, so this the first evaluation must be done here and
                ! passed to the routine.
                call derivs(t_step, x_old, dx_first)
               
                ! Main integration loop
                do while (t_step < tf)
                        do
                                ! Attempt a step of size h
                                call DormandPrinceStep(t_step, x_old, &
                                        dx_first, x_new, x_embed, dx_last, &
                                        h, num_vars, derivs)

                                ! Error calculation for embedded formula
                                errscale = rtol * max(x_old, x_new) + atol

                                error = 0
                                do i = 1,num_vars
                                        error = error + ((x_new(i)-x_embed(i)) &
                                                / errscale(i))**2
                                end do
                                error = sqrt(error/num_vars)

                                ! If the error is less than 1 we accept the step
                                if (error <= 1) exit

                                ! Step rejected, resize h
                                h_new = h * SAFETY_FACTOR * &
                                        min(max((1/error)**(1.0/5.0), MIN_RATIO), 1.0)
                                        ! Step size cannot increase on rejection
                                
                                ! If the new step is too small then the
                                ! dependant variable will not change and the
                                !integrator will loop infinitely.
                                ! This same logic is repeated when resizing
                                ! after a step is accepted.
                                if (t_step + h_new == t_step) then
                                        write(error_unit,*) "Effectively zero step size"
                                        write(error_unit,*) "Try lowering tolerance"

                                        ! Maybe force a larger step instead of
                                        ! aborting the procedure here?
                                        return
                                end if

                                ! Set step size to new step size
                                ! The variable h_new is redundant unless we
                                ! determine how to handle an effectively zero
                                ! step size without aborting.
                                h = h_new
                        end do

                        ! Step accepted, add to output
                        num_points = num_points + 1

                        ! Check if we need more space to store output
                        if (num_points > out_size) then
                                ! Jump to allocation routine
                                call ResizeOutput(t, x, num_vars, out_size, &
                                        alloc_result)

                                if (alloc_result == -1) then
                                        ! Allocation failure has occured
                                        ! Notice to stderr is contained in
                                        ! ResizeOutput subroutine

                                        ! User can still keep successful steps
                                        num_points = num_points - 1

                                        ! Abort integration
                                        return
                                end if
                        end if

                        ! Update current t and x
                        t_step = t_step + h

                        t(num_points) = t_step
                        x(:,num_points) = x_new
                        x_old = x_new

                        ! Resize h for next step
                        h_new = h * SAFETY_FACTOR * &
                                min(max((1/error)**(1.0/5.0), MIN_RATIO), MAX_RATIO)
                        
                        ! Check if the new step goes past the end of the interval
                        if (t_step + h_new > tf) then
                                ! Last step will stop at tf
                                h_new = tf - t_step
                        
                        ! Check if stepsize is effectively zero 
                        else if (t_step + h_new == t_step) then
                                write(error_unit,*) "Effectively zero step size"
                                write(error_unit,*) "Try lowering tolerance"

                                ! Abort integration
                                return
                        end if

                        ! Set step size to new step size
                        h = h_new
                        ! Derivative at the end of this step is the derivative
                        ! at the start of the next step
                        dx_first = dx_last
                end do

        end subroutine DormandPrinceController

        subroutine DormandPrinceStep(t, xin, dx1, xout, x_embed, dx7, h, &
                        num_vars, derivs)
                ! Takes a single step of size h. Outputs both the result from
                ! the main method and the embedded method.
                ! This stepper uses the First Same As Last property of the
                ! algorithm, meaning the derivative at the end of the interval
                ! is the same as the derivative at the start of the next
                ! interval. To take advantage of this the derivative at the
                ! start of the interval is passed to this subroutine to reduce
                ! the number of function evaluations. Similarly, the derivative
                ! at the end of the interval is returned as an argument.

                ! Values at start of step, initial derivative, step size
                real(kind=double), intent(in) :: t, xin(:), dx1(:), h
                ! Number of dependant variables, used for sizing dx()
                integer, intent(in) :: num_vars
                ! Calculated final values for both methods, including
                ! derivative at the end of the interval for FSAL
                real(kind=double), intent(out) :: xout(:), x_embed(:), dx7(:)
                ! Function to calculate derivative
                procedure(dxdt), pointer :: derivs

                ! Values returned from derivs
                real(kind=double) :: dx2(num_vars), dx3(num_vars), &
                        dx4(num_vars), dx5(num_vars), dx6(num_vars)

                ! First Step
                xout = xin + (h/5)*dx1

                ! Second Step
                call derivs(t+h/5, xout, dx2)
                xout = xin + (3*h/40)*dx1 + (9*h/40)*dx2

                ! Third Step
                call derivs(t+3*h/10, xout, dx3)
                xout = xin + (44*h/45)*dx1 - (56*h/15)*dx2 + (32*h/9)*dx3

                ! Fourth Step
                call derivs(t+4*h/5, xout, dx4)
                xout = xin + (19372*h/6561)*dx1 - (25360*h/2187)*dx2 + &
                        (64448*h/6561)*dx3 - (212*h/729)*dx4

                ! Fifth Step
                call derivs(t+h, xout, dx5)
                xout = xin + (9017*h/3168)*dx1 - (355*h/33)*dx2 + &
                        (46732*h/5247)*dx3 + (49*h/176)*dx4 - &
                        (5103*h/18656)*dx5

                ! Sixth Step
                call derivs(t+h, xout, dx6)
                xout = xin + (35*h/384)*dx1 + (500*h/1113)*dx3 + &
                        (125*h/192)*dx4 - (2187*h/6784)*dx5 + (11*h/84)*dx6

                ! Seventh Step (first step of next interval)
                call derivs(t+h, xout, dx7)
                
                ! Embeded lower order method
                x_embed = xin + (5179*h/57600)*dx1 + (7571*h/16695)*dx3 + &
                        (393*h/640)*dx4 - (92097*h/339200)*dx5 + &
                        (187*h/2100)*dx6 + (h/40)*dx7
        end subroutine DormandPrinceStep

        subroutine ResizeOutput(t, x, num_vars, out_size, alloc_result)
                ! Allocation routine for when more space is needed to store
                ! steps. Attempts to double the size of t() and x(). Upon
                ! success the new memory is usable. If allocation fails, a
                ! message is output to stderr and alloc_result is set to -1
                ! so the controller routine can abort.

                real(kind=double), allocatable, intent(inout) :: t(:), x(:,:)
                ! Memory to resize
                integer, intent(in) :: num_vars
                ! Number of dependant variables, defines shape of x array
                integer, intent(inout) :: out_size
                ! Current number of steps output can hold
                integer, intent(out) :: alloc_result
                ! Signal to the parent routine for allocation success or
                ! failure. Upon success alloc_result is set to 0, upon failure
                ! it is set to -1.
                
                real(kind=double), allocatable :: tmp_t(:), tmp_x(:,:)
                ! Allocation is done to temp arrays and moved to t and x so a
                ! failure doesn't jeopardize our existing data
                integer :: i, alloc_stat1 = 0, alloc_stat2 = 0
                ! Iterator and result of each allocation

                ! Attempt allocation with double the current size
                allocate(tmp_t(out_size*2), stat=alloc_stat1)

                allocate(tmp_x(num_vars, out_size*2), &
                        stat=alloc_stat2)

                ! Check if either allocation failed
                if (alloc_stat1/=0 .or. alloc_stat2/=0) then
                        ! Allocation failure
                        write(error_unit,*) "Out of memory!"
                        write(error_unit,*) "Aborting integration"

                        alloc_result = -1

                        ! If we successfully allocated tmp_t but not tmp_x we
                        ! don't want to needlessly hold on to the extra memory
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

                ! Size of arrays is now double the previous size
                out_size = out_size * 2
        end subroutine ResizeOutput

end module AlgDormandPrince
