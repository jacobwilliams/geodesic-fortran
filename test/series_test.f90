!*****************************************************************************************
!>
!  Compare [[direct]] and [[inverse]] with the numerical integration of the geodesic
!  equations, which doesn't depend on the series expansions that are used in the library.
!
!  See: C. F. F. Karney, "Algorithms for geodesics", J. Geodesy 87(1), 43-55 (2013).

program series_test

    use geodesic_module, wp => geodesic_wp

    implicit none

    real(wp),parameter :: eps = epsilon(1.0_wp)
    real(wp),parameter :: pi = acos(-1.0_wp)
    real(wp),parameter :: deg2rad = pi/180.0_wp
    real(wp),parameter :: rad2deg = 180.0_wp/pi
    real(wp),parameter :: a = 2.0_wp !! equatorial radius

    !> flattening of each body
    real(wp),dimension(*),parameter :: f = [0.0_wp, 0.001_wp, 1.0_wp/298.0_wp, 1.0_wp/150.0_wp, -1.0_wp/150.0_wp, &
                                            0.02_wp, 0.1_wp]
    real(wp),parameter :: tol = 200.0_wp*eps !! error tolerance
    !> error tolerance for `f=0.1`, where the error is from the truncation of the series
    real(wp),parameter :: tol_large_f = max(tol, merge(1.0e-27_wp, 1.0e-9_wp, precision(1.0_wp) > 18))

    integer,parameter :: n_nodes = 30 !! number of nodes for the Gauss-Legendre quadrature
    integer,parameter :: n_panels = 4 !! number of intervals for the quadrature

    integer,parameter :: n_errors = 9
    character(len=*),dimension(n_errors),parameter :: names = [ &
        'direct (arc) s12 ', 'direct (arc) pos ', 'direct pos       ', 'direct azi2      ', 'inverse s12      ', &
        'inverse azi      ', 'reduced length   ', 'S12 direct       ', 'S12 inverse      ']

    real(wp),dimension(n_nodes) :: x, w !! quadrature nodes and weights
    real(wp),dimension(n_errors) :: errors
    integer :: i, j
    logical :: failed

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' series_test'
    write(*,*) '---------------'
    write(*,*) ''

    call gauss_legendre()
    failed = .false.
    do i = 1, size(f)
        call max_errors(f(i), errors)
        write(*,'(A,F10.6)') ' f = ', f(i)
        do j = 1, n_errors
            write(*,'(5X,A,1P,E12.3)') names(j), errors(j)
        end do
        if (.not. all(errors <= merge(tol, tol_large_f, f(i) < 0.05_wp))) failed = .true. ! also fails for NaNs
    end do
    write(*,*) ''
    if (failed) error stop 'series_test failed'
    write(*,*) 'All tests passed'

    contains

    !> Max errors for a set of geodesics. The lengths are relative to `a`, the areas to `a**2`,
    !  and the angles are in radians.
    subroutine max_errors(f, errors)
        real(wp),intent(in) :: f !! flattening
        real(wp),dimension(n_errors),intent(out) :: errors

        real(wp) :: b, e2, ep2, sa0, ca0, k2, sig1, sig2, c2, e
        real(wp) :: lat1, azi1, lat2, azi2, lon12, s12, m12, SS12, omg12, J12 ! from the integration
        real(wp) :: lat2_, lon2_, azi1_, azi2_, s12_, a12_, m12_, MM12, MM21, SS12_
        real(wp),dimension(4) :: integrals
        integer :: i, j, k

        errors = 0.0_wp
        b   = a*(1.0_wp-f)
        e2  = f*(2.0_wp-f)
        ep2 = e2/(1.0_wp-e2)
        e   = sqrt(abs(e2))
        if (f > 0.0_wp) then
            c2 = (a**2 + b**2*atanh(e)/e)/2.0_wp
        else if (f < 0.0_wp) then
            c2 = (a**2 + b**2*atan(e)/e)/2.0_wp
        else
            c2 = a**2
        end if

        do i = 5, 85, 10 ! azimuth at the equator (deg)
            sa0 = sin(i*deg2rad)
            ca0 = cos(i*deg2rad)
            k2  = ep2*ca0**2
            do j = -85, 85, 17 ! arc length from the equator to the first point (deg)
                do k = 10, 150, 20 ! arc length of the geodesic (deg)
                    sig1 = j*deg2rad
                    sig2 = (j+k)*deg2rad

                    ! get the exact solution by integrating:
                    integrals = integrate(sig1, sig2, f, ep2, k2)
                    lat1  = atan2(ca0*sin(sig1), (1.0_wp-f)*hypot(ca0*cos(sig1), sa0))
                    lat2  = atan2(ca0*sin(sig2), (1.0_wp-f)*hypot(ca0*cos(sig2), sa0))
                    azi1  = atan2(sa0, ca0*cos(sig1))
                    azi2  = atan2(sa0, ca0*cos(sig2))
                    omg12 = atan2(sa0*sin(sig2-sig1), cos(sig1)*cos(sig2) + sa0**2*sin(sig1)*sin(sig2))
                    s12   = b*integrals(1)
                    J12   = integrals(2)
                    lon12 = omg12 - f*sa0*integrals(3)
                    m12   = b*(sqrt(1.0_wp+k2*sin(sig2)**2)*cos(sig1)*sin(sig2) - &
                               sqrt(1.0_wp+k2*sin(sig1)**2)*sin(sig1)*cos(sig2) - cos(sig1)*cos(sig2)*J12)
                    SS12  = c2*(azi2-azi1) + e2*a**2*ca0*sa0*integrals(4)

                    ! direct, with the arc length:
                    call direct(a, f, lat1*rad2deg, 0.0_wp, azi1*rad2deg, real(k,wp), 1, lat2_, lon2_, azi2_, 15, &
                                s12_, m12_, MM12, MM21, SS12_)
                    errors(1) = max(errors(1), abs(s12_-s12)/a)
                    errors(2) = max(errors(2), position_error(lat2_, lon2_, lat2, lon12))
                    errors(7) = max(errors(7), abs(m12_-m12)/a)
                    errors(8) = max(errors(8), abs(SS12_-SS12)/a**2)

                    ! direct, with the distance:
                    call direct(a, f, lat1*rad2deg, 0.0_wp, azi1*rad2deg, s12, 0, lat2_, lon2_, azi2_, 15, &
                                a12_, m12_, MM12, MM21, SS12_)
                    errors(3) = max(errors(3), position_error(lat2_, lon2_, lat2, lon12))
                    errors(4) = max(errors(4), abs(azi2_*deg2rad-azi2))

                    ! inverse:
                    call inverse(a, f, lat1*rad2deg, 0.0_wp, lat2*rad2deg, lon12*rad2deg, s12_, azi1_, azi2_, 15, &
                                 a12_, m12_, MM12, MM21, SS12_)
                    errors(5) = max(errors(5), abs(s12_-s12)/a)
                    errors(6) = max(errors(6), abs(azi1_*deg2rad-azi1)*abs(m12)/a, abs(azi2_*deg2rad-azi2)*abs(m12)/a)
                    errors(9) = max(errors(9), abs(SS12_-SS12)/a**2*abs(m12)/a)
                end do
            end do
        end do

    end subroutine max_errors

    !> Distance (rad) between the computed point (deg) and the exact one (rad)
    pure real(wp) function position_error(lat_deg, lon_deg, lat, lon)
        real(wp),intent(in) :: lat_deg, lon_deg, lat, lon
        position_error = hypot(lat_deg*deg2rad - lat, (lon_deg*deg2rad - lon)*cos(lat))
    end function position_error

    !> Integrals for the distance, reduced length, longitude, and area (with `I4` multiplied by -1)
    pure function integrate(sig1, sig2, f, ep2, k2) result(s)
        real(wp),intent(in) :: sig1, sig2, f, ep2, k2
        real(wp),dimension(4) :: s

        real(wp) :: h, sn, v, r
        integer :: i, j

        s = 0.0_wp
        h = (sig2-sig1)/(2*n_panels)
        do i = 1, n_panels
            do j = 1, n_nodes
                sn = sin(sig1 + h*(2*i-1+x(j)))
                v  = k2*sn**2
                r  = sqrt(1.0_wp+v)
                s  = s + h*w(j)*[r, v/r, (2.0_wp-f)/(1.0_wp+(1.0_wp-f)*r), -divided_difference(ep2, v)*sn/2.0_wp]
            end do
        end do

    end function integrate

    !> `(t(x)-t(y))/(x-y)`, where `t(x) = x + sqrt(1/x+1)*asinh(sqrt(x))`
    pure real(wp) function divided_difference(x, y) result(d)
        real(wp),intent(in) :: x, y
        if (x == y) then ! only for a sphere
            d = 4.0_wp/3.0_wp
        else
            d = (t(x)-t(y))/(x-y)
        end if
    end function divided_difference

    pure real(wp) function t(x)
        real(wp),intent(in) :: x
        if (x > 0.0_wp) then
            t = x + sqrt(1.0_wp/x+1.0_wp)*asinh(sqrt(x))
        else if (x < 0.0_wp) then
            t = x + sqrt(-1.0_wp/x-1.0_wp)*asin(sqrt(-x))
        else
            t = 1.0_wp
        end if
    end function t

    !> Compute the Gauss-Legendre nodes and weights, using Newton's method.
    subroutine gauss_legendre()
        integer :: i, j, iter
        real(wp) :: z, p0, p1, p2, dp
        do i = 1, n_nodes
            z = cos(pi*(i-0.25_wp)/(n_nodes+0.5_wp))
            do iter = 1, 10
                p0 = 1.0_wp
                p1 = z
                do j = 2, n_nodes
                    p2 = ((2*j-1)*z*p1 - (j-1)*p0)/j
                    p0 = p1
                    p1 = p2
                end do
                dp = n_nodes*(z*p1-p0)/(z**2-1.0_wp)
                z  = z - p1/dp
            end do
            x(i) = z
            w(i) = 2.0_wp/((1.0_wp-z**2)*dp**2)
        end do
    end subroutine gauss_legendre

end program series_test
!*****************************************************************************************
