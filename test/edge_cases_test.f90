!*****************************************************************************************
!>
!  Edge case tests: points where the algorithms are nearly singular, unusual body shapes
!  and units, and the routines that are not covered by the other tests.

program edge_cases_test

    use geodesic_module, wp => geodesic_wp

    implicit none

    real(wp),parameter :: pi      = acos(-1.0_wp)
    real(wp),parameter :: deg2rad = pi/180.0_wp
    real(wp),parameter :: eps     = epsilon(1.0_wp)
    real(wp),parameter :: a_earth = 6378137.0_wp             !! equatorial radius [m]
    real(wp),parameter :: f_earth = 1.0_wp/298.257223563_wp  !! flattening
    real(wp),parameter :: b_earth = a_earth*(1.0_wp-f_earth) !! polar radius [m]
    character(len=*),dimension(4),parameter :: methods = ['Panou                  ', &
                                                          'Bektas                 ', &
                                                          'CartesianIntoGeodeticI ', &
                                                          'CartesianIntoGeodeticII'] !! triaxial methods

    integer :: n_failed !! number of failed checks
    integer,dimension(:),allocatable :: iseed !! for random number generator
    integer :: isize !! size of `iseed`

    write(*,*) ''
    write(*,*) '---------------'
    write(*,*) ' edge_cases_test'
    write(*,*) '---------------'
    write(*,*) ''

    n_failed = 0
    call random_seed(size=isize)
    allocate(iseed(isize)); iseed = 42
    call random_seed(put=iseed)

    call test_great_circle_distance()
    call test_geocentric_radius()
    call test_heikkinen_olson()
    call test_area()
    call test_direct_inverse()
    call test_inverse_vincenty()
    call test_direct_vincenty()
    call test_triaxial()

    if (n_failed > 0) then
        write(*,*) 'number of failed checks: ', n_failed
        error stop 'FAILURE'
    end if
    write(*,*) 'All tests passed'

    contains
!*****************************************************************************************

!*****************************************************************************************
!>
!  Check that an error is within the tolerance. This also fails for NaNs.

    subroutine check(name, err, tol)

    character(len=*),intent(in) :: name
    real(wp),intent(in) :: err
    real(wp),intent(in) :: tol

    if (.not. (abs(err) <= tol)) then
        n_failed = n_failed + 1
        if (n_failed <= 50) write(*,'(1X,1P,2(A,E12.4))') 'FAILED: '//name//': error =', err, ', tolerance =', tol
    end if

    end subroutine check
!*****************************************************************************************

!*****************************************************************************************
!>
!  Great circle distance, compared to exact cases and to a spherical geodesic.

    subroutine test_great_circle_distance()

    real(wp) :: u(4), d, s, azi1, azi2, x(5)
    integer :: i

    call check('gcd coincident', great_circle_distance(2.0_wp, 1.0_wp, 0.5_wp, 1.0_wp, 0.5_wp), 10*eps)
    call check('gcd antipodal',  great_circle_distance(2.0_wp, 0.0_wp, 0.5_wp, pi, -0.5_wp) - 2*pi, 100*eps)
    call check('gcd quarter',    great_circle_distance(2.0_wp, 0.0_wp, 0.0_wp, pi/2, 0.0_wp) - pi, 100*eps)
    call check('gcd pole',       great_circle_distance(2.0_wp, 0.3_wp, pi/2, 2.0_wp, 0.0_wp) - pi, 100*eps)

    do i = 1, 100
        call random_number(u)
        u = [360*u(1)-180, 180*u(2)-90, 360*u(3)-180, 180*u(4)-90]
        d = great_circle_distance(1.0_wp, u(1)*deg2rad, u(2)*deg2rad, u(3)*deg2rad, u(4)*deg2rad)
        call inverse(1.0_wp, 0.0_wp, u(2), u(1), u(4), u(3), s, azi1, azi2, 0, x(1), x(2), x(3), x(4), x(5))
        call check('gcd vs inverse', d-s, 1000*eps)
    end do

    end subroutine test_great_circle_distance
!*****************************************************************************************

!*****************************************************************************************
!>
!  Geocentric radius, compared to the norm of the surface point.

    subroutine test_geocentric_radius()

    real(wp) :: r(3), lat
    integer :: i

    call check('geocentric_radius zero',   geocentric_radius(0.0_wp, 0.0_wp, 1.0_wp), 0.0_wp)
    call check('geocentric_radius sphere', geocentric_radius(3.0_wp, 3.0_wp, 1.0_wp) - 3.0_wp, 100*eps)
    do i = -90, 90, 10
        lat = i*deg2rad
        call geodetic_to_cartesian(1.0_wp, 0.9_wp, lat, 0.4_wp, 0.0_wp, r)
        call check('geocentric_radius', geocentric_radius(1.0_wp, 0.9_wp, lat) - norm2(r), 100*eps)
    end do

    end subroutine test_geocentric_radius
!*****************************************************************************************

!*****************************************************************************************
!>
!  The biaxial cartesian to geodetic routines, for different units and body shapes.

    subroutine test_heikkinen_olson()

    real(wp) :: lat, lon, h
    real(wp),parameter :: tol = 100*eps
    real(wp),parameter :: olson_tol = max(tol, 1.0e-14_wp) !! olson is a series approximation

    ! the earth, in m, km, and earth radii:
    call check_biaxial('earth [m]',       a_earth, b_earth, 1.0e3_wp, tol, olson_tol)
    call check_biaxial('earth [m], low',  a_earth, b_earth, -1.0e6_wp, tol, olson_tol)
    call check_biaxial('earth [m], high', a_earth, b_earth, 2.0e7_wp, tol, olson_tol)
    call check_biaxial('earth [km]',      a_earth/1000, b_earth/1000, 1.0_wp, tol, olson_tol)
    call check_biaxial('earth [er]',      1.0_wp, b_earth/a_earth, 1.0e-3_wp, tol, olson_tol)
    ! other shapes:
    call check_biaxial('saturn [m]',      6.0268e7_wp, 5.4364e7_wp, 1.0e5_wp, tol, 1.0e-6_wp)
    call check_biaxial('moon [au]',       1.16178e-5_wp, 1.16038e-5_wp, 1.0e-7_wp, tol, olson_tol)
    call check_biaxial('sphere',          a_earth, a_earth, 1.0e3_wp, tol, olson_tol)
    call check_biaxial('prolate',         b_earth, a_earth, 1.0e3_wp, tol, olson_tol)
    call check_biaxial('small body [km]', 10.0_wp, 9.0_wp, 0.1_wp, tol, 1.0e-6_wp)

    ! too close to the center for olson:
    call olson([1.0_wp, 2.0_wp, 3.0_wp], a_earth, b_earth, h, lon, lat)
    call check('olson near center', max(abs(lat), abs(lon), h+huge(h)), 0.0_wp)

    end subroutine test_heikkinen_olson
!*****************************************************************************************

!*****************************************************************************************
!>
!  Round-trip check of [[heikkinen]] and [[olson]].

    subroutine check_biaxial(name, a, b, h0, tol1, tol2)

    character(len=*),intent(in) :: name
    real(wp),intent(in) :: a, b, h0
    real(wp),intent(in) :: tol1 !! tolerance for [[heikkinen]] (fraction of the radius)
    real(wp),intent(in) :: tol2 !! tolerance for [[olson]] (fraction of the radius)

    real(wp) :: r(3), r2(3), h, lon, lat
    integer :: i, j

    do i = -90, 90, 10
        do j = -180, 180, 45
            call geodetic_to_cartesian(a, b, i*deg2rad, j*deg2rad, h0, r)
            call heikkinen(r, a, b, h, lon, lat)
            call geodetic_to_cartesian(a, b, lat, lon, h, r2)
            call check('heikkinen '//name, norm2(r2-r)/max(a,norm2(r)), tol1)
            call olson(r, a, b, h, lon, lat)
            call geodetic_to_cartesian(a, b, lat, lon, h, r2)
            call check('olson '//name, norm2(r2-r)/max(a,norm2(r)), tol2)
        end do
    end do

    end subroutine check_biaxial
!*****************************************************************************************

!*****************************************************************************************
!>
!  Polygon areas, compared to a numerical integration of the surface area.

    subroutine test_area()

    real(wp),dimension(*),parameter :: fs = [0.0_wp, f_earth, -f_earth, 0.1_wp, -0.1_wp]
    real(wp),parameter :: tol = max(1.0e4_wp*eps, 1.0e-12_wp) !! (the algorithm is a series approximation)
    real(wp) :: AA, PP, total
    integer :: i

    do i = 1, size(fs)
        total = surface_area(fs(i))
        ! one octant, in both directions:
        call area(1.0_wp, fs(i), [0.0_wp,0.0_wp,90.0_wp], [0.0_wp,90.0_wp,0.0_wp], 3, AA, PP)
        call check('area of an octant', AA-total/8, tol)
        call area(1.0_wp, fs(i), [0.0_wp,0.0_wp,90.0_wp], [90.0_wp,0.0_wp,0.0_wp], 3, AA, PP)
        call check('area of an octant (clockwise)', AA+total/8, tol)
        ! a hemisphere (the perimeter is the equator):
        call area(1.0_wp, fs(i), [0.0_wp,0.0_wp,0.0_wp,0.0_wp], [0.0_wp,90.0_wp,180.0_wp,-90.0_wp], 4, AA, PP)
        call check('area of a hemisphere', abs(AA)-total/2, tol)
        call check('perimeter of a hemisphere', PP-2*pi, tol)
    end do

    end subroutine test_area
!*****************************************************************************************

!*****************************************************************************************
!>
!  Total surface area of an ellipsoid of revolution with an equatorial radius of 1, by
!  integrating over the sine of the parametric latitude. The substitution `tanh(t)` makes
!  the integrand decay exponentially, so the trapezoidal rule is accurate to roundoff.

    real(wp) function surface_area(f)

    real(wp),intent(in) :: f !! flattening

    integer,parameter :: n = 4000 !! number of steps
    real(wp) :: b, dt
    integer :: i

    b  = 1.0_wp - f
    dt = 80.0_wp/n
    surface_area = 0.0_wp
    do i = -n/2, n/2
        surface_area = surface_area + dt/cosh(i*dt)**2 * sqrt(b**2 + (1.0_wp-b**2)*tanh(i*dt)**2)
    end do
    surface_area = 2*pi*surface_area

    end function surface_area
!*****************************************************************************************

!*****************************************************************************************
!>
!  [[direct]] of the [[inverse]] solution must give the second point, for various shapes.

    subroutine test_direct_inverse()

    real(wp),dimension(*),parameter :: fs = [0.0_wp, f_earth, -f_earth, 0.02_wp, -0.02_wp, 0.1_wp, -0.1_wp]
    integer,parameter :: n = 1000 !! number of points for each case
    real(wp),parameter :: tol = max(1.0e4_wp*eps, 1.0e-12_wp) !! (the algorithm is a series approximation)
    real(wp) :: u(4), lat1, lon1, lat2, lon2, f, b, s, azi1, azi2, lat, lon, azi, x(5), r1(3), r2(3)
    integer :: i, j, k

    do k = 1, size(fs)
        f = fs(k)
        b = 1.0_wp - f
        do j = 1, 6
            do i = 1, n
                call random_number(u)
                lat1 = 180*u(1) - 90
                lon1 = 360*u(2) - 180
                lat2 = 180*u(3) - 90
                lon2 = 360*u(4) - 180
                select case (j)
                case(2) ! nearly antipodal
                    lat2 = -lat1 + (u(3)-0.5_wp)*400*f
                    lat2 = max(-90.0_wp, min(90.0_wp, lat2))
                    lon2 = lon1 + 180 + (u(4)-0.5_wp)*400*f
                case(3) ! equatorial
                    lat1 = 0.0_wp
                    lat2 = 0.0_wp
                case(4) ! short
                    lat1 = 0.9_wp*lat1
                    lat2 = lat1 + (u(3)-0.5_wp)*1.0e-3_wp
                    lon2 = lon1 + (u(4)-0.5_wp)*1.0e-3_wp
                case(5) ! pole
                    lat1 = sign(90.0_wp, u(1)-0.5_wp)
                case(6) ! same latitude
                    lat2 = sign(lat1, u(3)-0.5_wp)
                end select
                call inverse(1.0_wp, f, lat1, lon1, lat2, lon2, s, azi1, azi2, 0, x(1), x(2), x(3), x(4), x(5))
                call direct(1.0_wp, f, lat1, lon1, azi1, s, 0, lat, lon, azi, 0, x(1), x(2), x(3), x(4), x(5))
                call geodetic_to_cartesian(1.0_wp, b, lat*deg2rad,  lon*deg2rad,  0.0_wp, r1)
                call geodetic_to_cartesian(1.0_wp, b, lat2*deg2rad, lon2*deg2rad, 0.0_wp, r2)
                call check('direct vs inverse', norm2(r1-r2), tol)
            end do
        end do
        ! coincident points:
        do i = -90, 90, 5
            lat1 = i*0.99_wp
            call inverse(1.0_wp, f, lat1, 20.0_wp, lat1, 20.0_wp, s, azi1, azi2, 0, x(1), x(2), x(3), x(4), x(5))
            call check('inverse coincident', s, 0.0_wp)
        end do
    end do

    end subroutine test_direct_inverse
!*****************************************************************************************

!*****************************************************************************************
!>
!  [[inverse_vincenty]] compared to [[inverse]], including the nearly
!  antipodal points where the Vincenty iteration does not converge.

    subroutine test_inverse_vincenty()

    integer,parameter :: n = 2000 !! number of points for each case
    real(wp),parameter :: tol = max(1.0e-3_wp, 1000*eps*a_earth) !! tolerance [m]
    real(wp) :: u(4), b1, l1, b2, l2, s, faz, baz, sig, lam
    integer :: i, j, it, kind

    ! this one used to loop forever:
    call check_inverse_vincenty('non-convergent', f_earth, -4.1616788338027566e-01_wp, -2.7135710543981335_wp, &
                                4.1957169456203364e-01_wp, 4.3264583838006099e-01_wp, tol)

    do j = 1, 9
        do i = 1, n
            call random_number(u)
            b1 = (u(1)-0.5_wp)*pi
            b2 = (u(2)-0.5_wp)*pi
            l1 = (2*u(3)-1)*pi
            l2 = (2*u(4)-1)*pi
            select case (j)
            case(2) ! nearly antipodal
                b2 = -b1 + (u(2)-0.5_wp)*0.5_wp*deg2rad
                b2 = max(-pi/2, min(pi/2, b2))
                l2 = l1 + pi + (u(4)-0.5_wp)*deg2rad
            case(3) ! antipodal
                b2 = -b1
                l2 = l1 + pi
            case(4) ! equatorial
                b1 = 0.0_wp
                b2 = 0.0_wp
            case(5) ! equatorial and nearly antipodal
                b1 = 0.0_wp
                b2 = 0.0_wp
                l2 = l1 + pi*(1 - 0.01_wp*u(4))
            case(6) ! meridional
                l2 = l1
            case(7) ! pole
                b1 = sign(pi/2, u(1)-0.5_wp)
            case(8) ! longitudes that differ by more than one revolution
                l1 = l1 + 4*pi
            case(9) ! short
                b2 = b1 + (u(2)-0.5_wp)*1.0e-6_wp
                l2 = l1 + (u(4)-0.5_wp)*1.0e-6_wp
            end select
            call check_inverse_vincenty('earth', f_earth, b1, l1, b2, l2, tol)
            if (j==1) call check_inverse_vincenty('prolate', -f_earth, b1, l1, b2, l2, tol)
        end do
    end do

    ! coincident points
    call inverse_vincenty(a_earth, 1.0_wp/f_earth, 0.5_wp, 1.0_wp, 0.5_wp, 1.0_wp, faz, baz, s, it, sig, lam, kind)
    call check('inverse_vincenty coincident', s, tol)

    end subroutine test_inverse_vincenty
!*****************************************************************************************

!*****************************************************************************************
!>
!  Compare [[inverse_vincenty]] to [[inverse]] for one pair of points.

    subroutine check_inverse_vincenty(name, f, b1, l1, b2, l2, tol)

    character(len=*),intent(in) :: name
    real(wp),intent(in) :: f, b1, l1, b2, l2, tol

    real(wp) :: faz, baz, s, sig, lam, s0, azi1, azi2, x(5), u1, u2, cossig, r1(3), r2(3), lat2, lon2, baz2
    integer :: it, kind

    call inverse_vincenty(a_earth, 1.0_wp/f, b1, l1, b2, l2, faz, baz, s, it, sig, lam, kind)
    call inverse(a_earth, f, b1/deg2rad, l1/deg2rad, b2/deg2rad, l2/deg2rad, s0, azi1, azi2, 0, &
                 x(1), x(2), x(3), x(4), x(5))
    call check('inverse_vincenty '//name//': distance', s-s0, tol)

    ! following the forward azimuth must lead to the second point:
    call direct_vincenty(a_earth, f, b1, l1, faz, s, lat2, lon2, baz2)
    call geodetic_to_cartesian(a_earth, a_earth*(1.0_wp-f), lat2, lon2, 0.0_wp, r1)
    call geodetic_to_cartesian(a_earth, a_earth*(1.0_wp-f), b2, l2, 0.0_wp, r2)
    call check('inverse_vincenty '//name//': forward azimuth', norm2(r1-r2), 10*tol)

    ! the spherical distance and longitude difference must be consistent:
    u1 = atan2((1.0_wp-f)*sin(b1), abs(cos(b1)))
    u2 = atan2((1.0_wp-f)*sin(b2), abs(cos(b2)))
    cossig = sin(u1)*sin(u2) + cos(u1)*cos(u2)*cos(lam)
    call check('inverse_vincenty '//name//': sig, lam', cos(sig) - cossig, max(1.0e-9_wp, 1000*eps))

    end subroutine check_inverse_vincenty
!*****************************************************************************************

!*****************************************************************************************
!>
!  [[direct_vincenty]] compared to [[direct]].

    subroutine test_direct_vincenty()

    real(wp),parameter :: tol = max(1.0e-3_wp, 1000*eps*a_earth) !! tolerance [m]
    real(wp) :: u(4), b1, l1, faz, s, lat, lon, baz, lat2, lon2, azi2, x(5), r1(3), r2(3), f
    integer :: i, j

    do j = 1, 6
        do i = 1, 1000
            call random_number(u)
            f   = f_earth
            b1  = (u(1)-0.5_wp)*pi
            l1  = (2*u(2)-1)*pi
            faz = 2*pi*u(3)
            s   = u(4)*2.0e7_wp
            select case (j)
            case(2) ! pole
                b1 = sign(pi/2, u(1)-0.5_wp)
            case(3) ! along the equator
                b1  = 0.0_wp
                faz = pi/2
            case(4) ! coincident
                s = 0.0_wp
            case(5) ! backwards
                s = -s
            case(6) ! sphere
                f = 0.0_wp
            end select
            call direct_vincenty(a_earth, f, b1, l1, faz, s, lat, lon, baz)
            call direct(a_earth, f, b1/deg2rad, l1/deg2rad, faz/deg2rad, s, 0, lat2, lon2, azi2, 0, &
                        x(1), x(2), x(3), x(4), x(5))
            call geodetic_to_cartesian(a_earth, a_earth*(1.0_wp-f), lat, lon, 0.0_wp, r1)
            call geodetic_to_cartesian(a_earth, a_earth*(1.0_wp-f), lat2*deg2rad, lon2*deg2rad, 0.0_wp, r2)
            call check('direct_vincenty', norm2(r1-r2), tol)
        end do
    end do

    end subroutine test_direct_vincenty
!*****************************************************************************************

!*****************************************************************************************
!>
!  The triaxial cartesian to geodetic routines, for different shapes and units.

    subroutine test_triaxial()

    call check_triaxial('earth [m]', 6378137.0_wp, 6378102.0_wp, 6356752.0_wp)
    call check_triaxial('unit body', 1.0_wp, 0.9_wp, 0.5_wp)
    call check_triaxial('phobos [au]', 8.7e-8_wp, 7.6e-8_wp, 6.1e-8_wp)
    call check_triaxial('haumea [km]', 1161.0_wp, 852.0_wp, 513.0_wp)
    call check_triaxial('jupiter size [m]', 7.1492e7_wp, 7.1e7_wp, 6.6854e7_wp)
    call check_triaxial('flat body', 1.0e4_wp, 9.0e3_wp, 1.0e3_wp)
    call check_triaxial('oblate',    6378137.0_wp, 6378137.0_wp, 6356752.0_wp)
    call check_triaxial('ay=az',     6378137.0_wp, 6356752.0_wp, 6356752.0_wp)
    call check_triaxial('sphere',    1.0_wp, 1.0_wp, 1.0_wp)
    call check_triaxial_evolute()

    end subroutine test_triaxial
!*****************************************************************************************

!*****************************************************************************************
!>
!  Points very close to the evolute. Just above the cusp on the x-axis, the latitude varies with
!  the cube root of `z`, so a very small `z` can't be neglected. For the other points, the equation
!  being solved can't be evaluated accurately enough to find the root to full precision, so
!  this also checks that the iterations stop.

    subroutine check_triaxial_evolute()

    real(wp),parameter :: ax = 1.0_wp, ay = 0.9_wp, az = 0.5_wp
    real(wp),parameter :: x  = (ax**2-az**2)/ax !! the cusp
    real(wp),parameter :: d  = (ax**2-az**2)/az**2

    real(wp) :: z, k, phi, lambda, h, u(2), r(3), r2(3)
    integer :: i

    do i = 3, 6
        z = az * eps / 2.0_wp**i
        k = ((z/az)**2 * d/2)**(1.0_wp/3.0_wp) ! leading term of the series for small z
        call cartesian_to_geodetic_triaxial(ax, ay, az, [x,0.0_wp,z], 0.0_wp, phi, lambda, h)
        call check('evolute cusp: latitude', phi/atan2(z/az/k, x/az/d) - 1.0_wp, 0.05_wp)
        call check('evolute cusp: longitude', lambda, eps)
        call check('evolute cusp: altitude', h + az*norm2([x/az/d, z/az/k]), 10*eps**(2.0_wp/3.0_wp))
    end do

    do i = 1, 20000
        call random_number(u)
        r = [(ax**2-az**2)/ax*cos(2*pi*u(1)), (ay**2-az**2)/ay*sin(2*pi*u(1)), &
             az*10.0_wp**(-u(2)*min(60, range(1.0_wp)/3))]
        call cartesian_to_geodetic_triaxial(ax, ay, az, r, 0.0_wp, phi, lambda, h)
        call geodetic_to_cartesian_triaxial(ax, ay, az, phi, lambda, h, r2)
        call check('near evolute', norm2(r2-r), 100*eps)
    end do

    ! the methods that use polynomials have to avoid underflows when z is very small:
    do i = 1, 5000
        call random_number(u)
        r = [(ax**2-az**2)/ax*cos(2*pi*u(1)), (ay**2-az**2)/ay*sin(2*pi*u(1)), 0.0_wp] * 2*u(2)
        call random_number(u)
        r(3) = az*10.0_wp**(-u(2)*min(60, range(1.0_wp)/2))
        call check_triaxial_point('tiny z', ax, ay, az, r, 0.0_wp, 100*eps)
        r(2) = 0.0_wp
        call check_triaxial_point('tiny z, ay=az', ax, az, az, r, 0.0_wp, 100*eps)
    end do
    r = [0.01_wp*x, 0.0_wp, az*sqrt(tiny(1.0_wp))/1000] ! the square of z/az can't be represented accurately
    call check_triaxial_point('very tiny z, ay=az', ax, az, az, r, 0.0_wp, 100*eps)

    end subroutine check_triaxial_evolute
!*****************************************************************************************

!*****************************************************************************************
!>
!  Check the triaxial routines near all of the singularities: the axes, the principal
!  planes, the surface, and the evolute (where the closest surface point is not unique).

    subroutine check_triaxial(name, ax, ay, az)

    character(len=*),intent(in) :: name
    real(wp),intent(in) :: ax, ay, az

    integer,parameter  :: n = 300 !! number of points for each case
    integer,parameter  :: min_exponent = max(-25, -range(1.0_wp)/3) !! for the points near the axes
    real(wp),parameter :: tol  = 10*tiny(1.0_wp) !! tolerance for the routines
    real(wp),parameter :: ctol = 1.0e5_wp*eps    !! tolerance for the checks (fraction of the radius)

    real(wp) :: u(4), r(3), kx, ky, g, scale
    integer :: i, j

    ! the evolute in the xy plane:
    kx = (ax-az)*(ax+az)/ax
    ky = (ay-az)*(ay+az)/ay

    do j = 1, 11
        do i = 1, n
            call random_number(u)
            g = 2*pi*u(1)
            scale = 10.0_wp**(min_exponent*u(4))
            select case (j)
            case(1) ! anywhere
                r = 2*(2*u(1:3)-1)*[ax,ay,az]
            case(2) ! concentrated at the center
                r = 2*(2*u(1:3)-1)*[ax,ay,az]*10.0_wp**(-5*u(4))
            case(3) ! on the evolute
                r = [kx*cos(g), ky*sin(g), 0.0_wp]
                if (mod(i,2)==0) r = r*(1 + (u(2)-0.5_wp)*1.0e4_wp*eps)
            case(4) ! near the evolute
                r = [kx*cos(g), ky*sin(g), az*(2*u(2)-1)*scale]
            case(5) ! near the z axis
                r = [ax*scale, ay*scale*u(1), 2*az*(2*u(2)-1)]
            case(6) ! near the x axis
                r = [2*ax*(2*u(1)-1), ay*scale, az*scale*u(2)]
            case(7) ! near the y axis
                r = [ax*scale, 2*ay*(2*u(1)-1), az*scale*u(2)]
            case(8) ! principal planes
                r = 2*(2*u(1:3)-1)*[ax,ay,az]
                r(1+mod(i,3)) = 0.0_wp
            case(9) ! axes
                r = 0.0_wp
                r(1+mod(i,3)) = 2*(2*u(1)-1)*ax
            case(10) ! axes, near the center
                r = 0.0_wp
                r(1+mod(i,3)) = (2*u(1)-1)*kx
            case(11) ! surface
                call geodetic_to_cartesian_triaxial(ax, ay, az, asin(2*u(2)-1), g, 0.0_wp, r)
            end select
            call check_triaxial_point(name, ax, ay, az, r, tol, ctol)
        end do
    end do
    call check_triaxial_point(name//' center', ax, ay, az, [0.0_wp, 0.0_wp, 0.0_wp], tol, ctol)

    end subroutine check_triaxial
!*****************************************************************************************

!*****************************************************************************************
!>
!  Check one point with all the triaxial routines: the result has to convert back to the same
!  point, and all the routines must return the closest point on the surface (except for Bektas,
!  which does not always do this inside the body).

    subroutine check_triaxial_point(name, ax, ay, az, r, tol, ctol)

    character(len=*),intent(in) :: name
    real(wp),intent(in) :: ax, ay, az, r(3), tol, ctol

    real(wp) :: phi, lambda, h(4), r2(3), rscale
    integer :: i, n_before

    n_before = n_failed
    rscale = max(ax, norm2(r))
    do i = 1, 4
        select case (i)
        case(1); call cartesian_to_geodetic_triaxial(  ax, ay, az, r, tol, phi, lambda, h(i))
        case(2); call cartesian_to_geodetic_triaxial_2(ax, ay, az, r, tol, phi, lambda, h(i))
        case(3); call CartesianIntoGeodeticI(          ax, ay, az, r, phi, lambda, h(i), tol)
        case(4); call CartesianIntoGeodeticII(         ax, ay, az, r, phi, lambda, h(i), tol)
        end select
        call geodetic_to_cartesian_triaxial(ax, ay, az, phi, lambda, h(i), r2)
        call check(trim(methods(i))//' '//name, norm2(r2-r)/rscale, ctol)
        if (i>2) call check(trim(methods(i))//' '//name//': closest', (h(i)-h(1))/rscale, ctol)
    end do
    if (n_failed > n_before .and. n_failed <= 50) write(*,'(1X,A,1P,3E26.16)') '   r = ', r

    end subroutine check_triaxial_point
!*****************************************************************************************

end program edge_cases_test
