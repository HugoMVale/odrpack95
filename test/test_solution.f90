module test_solution_m
   !! Problems from the literature.

   use iso_c_binding, only: c_ptr
   use iso_fortran_env, only: dp => real64
   implicit none

   ! Arguments of `odr` for the current problem, and number of its data set
   integer :: n, m, q, np, setno
   integer, allocatable :: ifixb(:), ifixx(:, :)
   real(dp), allocatable :: beta(:), x(:, :), y(:, :), delta(:, :), lower(:), upper(:), &
                            we(:, :, :), wd(:, :, :), sclb(:), scld(:, :), stpb(:), stpd(:, :)

contains

   subroutine set_inputs(number, full)
   !! Set the data of a problem, the starting values, and the default values of the other arguments.

      integer, intent(in) :: number
         !! Number of the data set. Number 2 of the original ODRPACK95 tests was never used.
      logical, intent(in), optional :: full
         !! Whether the weights and steps are given for each observation.

      setno = number
      select case (setno)
      case (1)
         ! Boggs, Byrd and Schnabel, 1985, example 1
         m = 1
         q = 1
         call set_problem( &
            start=[1.0_dp, 1.0_dp], &
            table=[-0.119569795672791172E+1_dp, -0.213701920211315155E-1_dp, &
                   -0.128023349509594288E+1_dp, 0.494813247025012969E-1_dp, &
                   -0.125270693343174591E+1_dp, 0.127889194935560226_dp, &
                   -0.996698267935287383_dp, 0.128615394085645676_dp, &
                   -0.104681033065801934E+1_dp, 0.232544285655021667_dp, &
                   -0.146724952092847308E+1_dp, 0.268151108026504516_dp, &
                   -0.123366891873487528E+1_dp, 0.309041029810905456_dp, &
                   -0.165665097907185554E+1_dp, 0.405991539210081099_dp, &
                   -0.168476460930907119E+1_dp, 0.376611424833536147_dp, &
                   -0.198571971169224491E+1_dp, 0.475875890851020811_dp, &
                   -0.195691696638051344E+1_dp, 0.499246935397386550_dp, &
                   -0.211871342665769836E+1_dp, 0.536615037024021147_dp, &
                   -0.268642932558671020E+1_dp, 0.581830765902996060_dp, &
                   -0.281123260058024347E+1_dp, 0.684512710422277446_dp, &
                   -0.328704486581785920E+1_dp, 0.660219819694757458_dp, &
                   -0.423062993461887032E+1_dp, 0.766990323960781092_dp, &
                   -0.512043906552226903E+1_dp, 0.808270426690578456_dp, &
                   -0.731032616379005535E+1_dp, 0.897410020083189004_dp, &
                   -0.109002759485608993E+2_dp, 0.959199774116277687_dp, &
                   -0.251810238510370206E+2_dp, 0.914675474762916558_dp, &
                   0.100123028650879944E+3_dp, 0.997759691476821892_dp, &
                   0.168225085871915048E+2_dp, 0.107136870384216308E+1_dp, &
                   0.894830510866913009E+1_dp, 0.108033321037888526E+1_dp, &
                   0.645853815227747004E+1_dp, 0.116064198672771453E+1_dp, &
                   0.498218564760117328E+1_dp, 0.119080889359116553E+1_dp, &
                   0.382971664718710476E+1_dp, 0.129418875187635420E+1_dp, &
                   0.344116492497344184E+1_dp, 0.135594148099422453E+1_dp, &
                   0.276840496973858949E+1_dp, 0.135302808716893195E+1_dp, &
                   0.259521665196956666E+1_dp, 0.137994666010141371E+1_dp, &
                   0.205996022794557661E+1_dp, 0.147630019545555113E+1_dp, &
                   0.197939614345337836E+1_dp, 0.153450708076357840E+1_dp, &
                   0.156739340562905589E+1_dp, 0.152805351451039313E+1_dp, &
                   0.159032057073028366E+1_dp, 0.157147316247224806E+1_dp, &
                   0.173102268158937949E+1_dp, 0.166649596005678175E+1_dp, &
                   0.155512561664824758E+1_dp, 0.166505665838718412E+1_dp, &
                   0.149635994944133260E+1_dp, 0.175214128553867338E+1_dp, &
                   0.147487601463073568E+1_dp, 0.180567992463707922E+1_dp, &
                   0.117244575233306998E+1_dp, 0.184624404296278952E+1_dp, &
                   0.910931336069172580_dp, 0.195568727388978002E+1_dp, &
                   0.126172980914513272E+1_dp, 0.199326394036412237E+1_dp])
      case (3)
         ! Boggs, Byrd and Schnabel, 1985, example 3
         m = 1
         q = 1
         call set_problem( &
            start=[0.281887509408440189E-5_dp, -0.231290549212363845E-2_dp, &
                   0.583035555572801965E+1_dp, 0.000000000000000000_dp, 0.406910776203121026E+8_dp, &
                   0.138001105225000000E-2_dp, 0.596038513209999999E-1_dp, &
                   0.670582099359999998E+1_dp, 0.106994410000000000E+10_dp], &
            table=[0.988227696721327788_dp, 0.25E-8_dp, 0.988268083998559958_dp, 0.64E-8_dp, &
                   0.988341022958438831_dp, 1.0E-8_dp, 0.988380557606306446_dp, 0.9E-7_dp, &
                   0.988275062411751338_dp, 1.0E-6_dp, 0.988326680176446987_dp, 0.4E-5_dp, &
                   0.988306058860433439_dp, 0.9E-5_dp, 0.988292880079125555_dp, 0.16E-4_dp, &
                   0.988305279259496905_dp, 0.36E-4_dp, 0.988278142019574202_dp, 0.64E-4_dp, &
                   0.988224953369819946_dp, 1.0E-4_dp, 0.988111989169778223_dp, 0.144E-3_dp, &
                   0.988045627103840613_dp, 0.225E-3_dp, 0.987913715667047655_dp, 0.400E-3_dp, &
                   0.987841994238525678_dp, 0.625E-3_dp, 0.987638450432434270_dp, 0.900E-3_dp, &
                   0.987587364331771395_dp, 0.1225E-2_dp, 0.987576264149633684_dp, 0.1600E-2_dp, &
                   0.987539209110983643_dp, 0.2025E-2_dp, 0.987621143807705698_dp, 0.25E-2_dp, &
                   0.988023229785526217_dp, 0.36E-2_dp, 0.988558376710994197_dp, 0.49E-2_dp, &
                   0.989304775352439885_dp, 0.64E-2_dp, 0.990210452265710472_dp, 0.81E-2_dp, &
                   0.991095950592263900_dp, 1.00E-2_dp, 0.991475677297119272_dp, 0.11025E-1_dp, &
                   0.991901306250746771_dp, 0.12100E-1_dp, 0.992619222425303263_dp, 0.14400E-1_dp, &
                   0.993617037631973475_dp, 0.16900E-1_dp, 0.994727321698030676_dp, 0.19600E-1_dp, &
                   0.996523114720326189_dp, 0.25600E-1_dp, 0.998036909563764020_dp, 0.32400E-1_dp, &
                   0.999151968626971372_dp, 0.40000E-1_dp, &
                   0.100017083706131769E+1_dp, 0.50625E-1_dp, &
                   0.100110046382923523E+1_dp, 0.75625E-1_dp, &
                   0.100059103180404652E+1_dp, 0.12250_dp, 0.999211829791257561_dp, 0.16000_dp, &
                   0.994711451526761862_dp, 0.25000_dp, 0.989844132928847109_dp, 0.33640_dp, &
                   0.987234104554490439_dp, 0.38440_dp, 0.980928240178404887_dp, 0.49_dp, &
                   0.970888680366055576_dp, 0.64_dp, 0.960043769857327398_dp, 0.81_dp, &
                   0.947277159259551068_dp, 1.00_dp])
      case (4)
         ! Himmelblau, 1970, example 6.2-4, page 188
         m = 2
         q = 1
         call set_problem( &
            start=[3.0_dp, 3.0_dp, -0.5_dp], &
            table=[2.93_dp, 0.0_dp, 0.0_dp, 1.95_dp, 0.0_dp, 1.0_dp, 0.81_dp, 0.0_dp, 2.0_dp, &
                   0.58_dp, 0.0_dp, 3.0_dp, 5.90_dp, 1.0_dp, 0.0_dp, 4.74_dp, 1.0_dp, 1.0_dp, &
                   4.18_dp, 1.0_dp, 2.0_dp, 4.05_dp, 1.0_dp, 2.0_dp, 9.03_dp, 2.0_dp, 0.0_dp, &
                   7.85_dp, 2.0_dp, 1.0_dp, 7.22_dp, 2.0_dp, 2.0_dp, 8.50_dp, 2.5_dp, 2.0_dp, &
                   9.81_dp, 2.9_dp, 1.8_dp])
      case (5)
         ! Draper and Smith, 1981, exercise I, pages 521-522
         m = 2
         q = 1
         call set_problem( &
            start=[0.01155_dp, 5000.0_dp], &
            table=[0.912_dp, 109.0_dp, 600.0_dp, 0.382_dp, 65.0_dp, 640.0_dp, &
                   0.397_dp, 1180.0_dp, 600.0_dp, 0.376_dp, 66.0_dp, 640.0_dp, &
                   0.342_dp, 1270.0_dp, 600.0_dp, 0.358_dp, 69.0_dp, 640.0_dp, &
                   0.348_dp, 1230.0_dp, 600.0_dp, 0.376_dp, 68.0_dp, 640.0_dp])
      case (6)
         ! Powell and Macdonald, 1972, tables 7 and 8, pages 153-154
         m = 1
         q = 1
         call set_problem( &
            start=[25.0_dp, 30.0_dp, 6.0_dp], &
            table=[26.38_dp, 1.0_dp, 25.79_dp, 2.0_dp, 25.29_dp, 3.0_dp, 24.86_dp, 4.0_dp, &
                   24.46_dp, 5.0_dp, 24.10_dp, 6.0_dp, 23.78_dp, 7.0_dp, 23.50_dp, 8.0_dp, &
                   23.24_dp, 9.0_dp, 23.00_dp, 10.0_dp, 22.78_dp, 11.0_dp, 22.58_dp, 12.0_dp, &
                   22.39_dp, 13.0_dp, 22.22_dp, 14.0_dp])
      case (7)
         ! Fuller, 1987, table 3.2.10, pages 244-245
         m = 2
         q = 1
         call set_problem( &
            start=[-1.0_dp, -3.0_dp, 0.09_dp, 0.02_dp, 0.08_dp], &
            table=[0.0_dp, 0.50_dp, -0.12_dp, 0.0_dp, 1.20_dp, -0.60_dp, 0.0_dp, 1.60_dp, -1.00_dp, &
                   0.0_dp, 1.86_dp, -1.40_dp, 0.0_dp, 2.12_dp, -2.54_dp, 0.0_dp, 2.36_dp, -3.36_dp, &
                   0.0_dp, 2.44_dp, -4.00_dp, 0.0_dp, 2.36_dp, -4.75_dp, 0.0_dp, 2.06_dp, -5.25_dp, &
                   0.0_dp, 1.74_dp, -5.64_dp, 0.0_dp, 1.34_dp, -5.97_dp, 0.0_dp, 0.90_dp, -6.32_dp, &
                   0.0_dp, -0.28_dp, -6.44_dp, 0.0_dp, -0.78_dp, -6.44_dp, &
                   0.0_dp, -1.36_dp, -6.41_dp, 0.0_dp, -1.90_dp, -6.25_dp, &
                   0.0_dp, -2.50_dp, -5.88_dp, 0.0_dp, -2.88_dp, -5.50_dp, &
                   0.0_dp, -3.18_dp, -5.24_dp, 0.0_dp, -3.44_dp, -4.86_dp])
      case (8)
         ! Bates and Watts, 1988, table A1.13, pages 280-281
         m = 1
         q = 2
         call set_problem( &
            start=[4.0_dp, 2.0_dp, 7.0_dp, 0.40_dp, 0.50_dp], &
            table=[4.220_dp, 0.136_dp, 30.0_dp, 4.167_dp, 0.167_dp, 50.0_dp, &
                   4.132_dp, 0.188_dp, 70.0_dp, 4.038_dp, 0.212_dp, 100.0_dp, &
                   4.019_dp, 0.236_dp, 150.0_dp, 3.956_dp, 0.257_dp, 200.0_dp, &
                   3.884_dp, 0.276_dp, 300.0_dp, 3.784_dp, 0.297_dp, 500.0_dp, &
                   3.713_dp, 0.309_dp, 700.0_dp, 3.633_dp, 0.311_dp, 1000.0_dp, &
                   3.540_dp, 0.314_dp, 1500.0_dp, 3.433_dp, 0.311_dp, 2000.0_dp, &
                   3.358_dp, 0.305_dp, 3000.0_dp, 3.258_dp, 0.289_dp, 5000.0_dp, &
                   3.193_dp, 0.277_dp, 7000.0_dp, 3.128_dp, 0.255_dp, 10000.0_dp, &
                   3.059_dp, 0.240_dp, 15000.0_dp, 2.984_dp, 0.218_dp, 20000.0_dp, &
                   2.934_dp, 0.202_dp, 30000.0_dp, 2.876_dp, 0.182_dp, 50000.0_dp, &
                   2.838_dp, 0.168_dp, 70000.0_dp, 2.798_dp, 0.153_dp, 100000.0_dp, &
                   2.759_dp, 0.139_dp, 150000.0_dp])
      case (9)
         ! Zwolak, Watson and Tyson, 2004
         m = 1
         q = 1
         call set_problem( &
            start=[200.0_dp, 5.0_dp], &
            table=[2.718281828459045_dp, 1.0_dp, 7.389056098930650_dp, 2.0_dp, &
                   148.4131591025766_dp, 5.0_dp, 403.4287934927353_dp, 6.0_dp])
      case (10)
         ! Zwolak, Watson and Tyson, 2005
         m = 1
         q = 1
         call set_problem( &
            start=[200.0_dp, 5.0_dp], &
            table=[2.718281828459045_dp, 1.0_dp, 7.389056098930650_dp, 2.0_dp, &
                   148.4131591025766_dp, 5.0_dp, 403.4287934927353_dp, 6.0_dp])
      case default
         error stop 'Unknown data set'
      end select

   contains

      subroutine set_problem(start, table)
      !! Set the arguments. `table` has the responses and the explanatory variables of the first
      !! observation, followed by those of the second one, etc.

         real(dp), intent(in) :: start(:), table(:)
         real(dp) :: yx(q + m, size(table)/(q + m))
         integer :: ld
         logical :: full_

         yx = reshape(table, shape(yx))
         n = size(yx, 2)
         np = size(start)

         full_ = .false.
         if (present(full)) full_ = full
         ld = merge(n, 1, full_)

         if (allocated(x)) deallocate (x, y, beta, lower, upper, delta, ifixb, ifixx, we, wd, &
                                       sclb, scld, stpb, stpd)
         allocate (x(n, m), y(n, q), beta(np), lower(np), upper(np), delta(n, m), ifixb(np), &
                   ifixx(n, m), we(ld, merge(q, 1, full_), q), wd(ld, merge(m, 1, full_), m), &
                   sclb(np), scld(n, m), stpb(np), stpd(ld, m))

         y = transpose(yx(:q, :))
         x = transpose(yx(q + 1:, :))
         beta = start
         lower = -huge(1.0_dp)
         upper = huge(1.0_dp)
         delta = 0.0_dp
         ifixb = -1
         ifixx = -1
         we = -1.0_dp
         wd = -1.0_dp
         sclb = -1.0_dp
         scld = -1.0_dp
         stpb = -1.0_dp
         stpd = -1.0_dp

      end subroutine set_problem

   end subroutine set_inputs

   subroutine fcn( &
      n, m, q, np, ldifx, beta, xplusd, ifixb, ifixx, ideval, f, fjacb, fjacd, istop, data)
   !! Models of all data sets. The derivatives for data sets 6, 7 and 8 are intentionally wrong.

      integer, intent(in) :: n, m, q, np, ldifx, ideval, ifixb(np), ifixx(ldifx, m)
      real(dp), intent(in) :: beta(np), xplusd(n, m)
      real(dp), intent(out) :: f(n, q), fjacb(n, np, q), fjacd(n, m, q)
      integer, intent(out) :: istop
      type(c_ptr), intent(in), value :: data

      real(dp), parameter :: pi = acos(-1.0_dp)
      real(dp) :: fac1(n), fac2(n), fac3(n), fac4(n), omega(n), phi(n), r(n), theta
      integer :: k
      logical :: eval_f, eval_fjacb, eval_fjacd

      istop = 0
      eval_f = mod(ideval, 10) /= 0
      eval_fjacb = mod(ideval/10, 10) /= 0
      eval_fjacd = mod(ideval/100, 10) /= 0

      ! The model must not be evaluated out of bounds
      if (any(lower > beta)) then
         istop = -1
         return
      elseif (any(upper < beta)) then
         istop = -2
         return
      end if

      select case (setno)
      case (1)
         if (beta(1) > 1.01_dp) then
            istop = 1
            return
         end if
         if (eval_f) f(:, 1) = beta(1)/(xplusd(:, 1) - beta(2))
         if (eval_fjacb) then
            fjacb(:, 1, 1) = 1/(xplusd(:, 1) - beta(2))
            fjacb(:, 2, 1) = beta(1)*(xplusd(:, 1) - beta(2))**(-2)
         end if
         if (eval_fjacd) fjacd(:, 1, 1) = -beta(1)*(xplusd(:, 1) - beta(2))**(-2)

      case (3)
         if (eval_f) then
            f(:, 1) = 0.0_dp
            do k = 1, 4
               f(:, 1) = f(:, 1) + beta(k)/(xplusd(:, 1) + beta(k + 5))
            end do
            f(:, 1) = f(:, 1) + beta(5)
         end if
         if (eval_fjacb) then
            fjacb(:, 5, 1) = 1.0_dp
            do k = 1, 4
               fjacb(:, k, 1) = 1/(xplusd(:, 1) + beta(k + 5))
               fjacb(:, k + 5, 1) = -beta(k)*(xplusd(:, 1) + beta(k + 5))**(-2)
            end do
         end if
         if (eval_fjacd) then
            fjacd(:, 1, 1) = 0.0_dp
            do k = 4, 1, -1
               fjacd(:, 1, 1) = fjacd(:, 1, 1) - beta(k)*(xplusd(:, 1) + beta(k + 5))**(-2)
            end do
         end if

      case (4)
         if (eval_f) f(:, 1) = beta(1)*xplusd(:, 1) + beta(2)*exp(beta(3)*xplusd(:, 2))
         if (eval_fjacb) then
            fjacb(:, 1, 1) = xplusd(:, 1)
            fjacb(:, 2, 1) = exp(beta(3)*xplusd(:, 2))
            fjacb(:, 3, 1) = beta(2)*exp(beta(3)*xplusd(:, 2))*xplusd(:, 2)
         end if
         if (eval_fjacd) then
            fjacd(:, 1, 1) = beta(1)
            fjacd(:, 2, 1) = beta(2)*exp(beta(3)*xplusd(:, 2))*beta(3)
         end if

      case (5)
         fac1 = 1/xplusd(:, 2) - 1/620.0_dp
         fac2 = exp(-beta(2)*fac1)
         fac3 = beta(1)*xplusd(:, 1)
         fac4 = exp(-fac3*fac2)
         if (eval_f) f(:, 1) = fac4
         if (eval_fjacb) then
            fjacb(:, 1, 1) = -fac4*xplusd(:, 1)*fac2
            fjacb(:, 2, 1) = fac4*fac3*fac2*fac1
         end if
         if (eval_fjacd) then
            fjacd(:, 1, 1) = -fac4*beta(1)*fac2
            fjacd(:, 2, 1) = -fac4*fac3*fac2*beta(2)/xplusd(:, 2)**2
         end if

      case (6)
         if (eval_f) f(:, 1) = beta(1)*(1 + beta(3)*xplusd(:, 1)/beta(2))**(-1/beta(3))
         if (eval_fjacb) fjacb = 0.0_dp
         if (eval_fjacd) fjacd(:, 1, 1) = xplusd(:, 1)

      case (7)
         if (eval_f) then
            f(:, 1) = beta(3)*(xplusd(:, 1) - beta(1))**2 &
                      + 2*beta(4)*(xplusd(:, 1) - beta(1))*(xplusd(:, 2) - beta(2)) &
                      + beta(5)*(xplusd(:, 2) - beta(2))**2 - 1.0_dp
         end if
         if (eval_fjacb) fjacb = 0.0_dp
         if (eval_fjacd) fjacd = 0.0_dp

      case (8)
         if (any(xplusd(:, 1) < 0.0_dp)) then
            istop = 1
            return
         end if
         if (eval_f) then
            theta = pi*beta(4)*0.5_dp
            omega = (2*pi*xplusd(:, 1)*exp(-beta(3)))**beta(4)
            phi = atan2(omega*sin(theta), 1 + omega*cos(theta))
            r = (beta(1) - beta(2)) &
                *sqrt((1 + omega*cos(theta))**2 + (omega*sin(theta))**2)**(-beta(5))
            f(:, 1) = beta(2) + r*cos(beta(5)*phi)
            f(:, 2) = r*sin(beta(5)*phi)
         end if
         if (eval_fjacb) fjacb = 0.0_dp
         if (eval_fjacd) fjacd = 0.0_dp

      case (9)
         if (eval_f) f(:, 1) = beta(1)*exp(beta(2)*xplusd(:, 1))
         if (eval_fjacb) then
            fjacb(:, 1, 1) = exp(beta(2)*xplusd(:, 1))
            fjacb(:, 2, 1) = beta(1)*xplusd(:, 1)*exp(beta(2)*xplusd(:, 1))
         end if
         if (eval_fjacd) fjacd(:, 1, 1) = beta(1)*beta(2)*exp(beta(2)*xplusd(:, 1))

      case (10)
         if (eval_f) f(:, 1) = beta(1)/2*exp(beta(2)*xplusd(:, 1))
         if (eval_fjacb) then
            fjacb(:, 1, 1) = exp(beta(2)*xplusd(:, 1))/2
            fjacb(:, 2, 1) = beta(1)/2*xplusd(:, 1)*exp(beta(2)*xplusd(:, 1))
         end if
         if (eval_fjacd) fjacd(:, 1, 1) = beta(1)/2*beta(2)*exp(beta(2)*xplusd(:, 1))
      end select

   end subroutine fcn

end module test_solution_m

program test_solution
   !! Compare the solutions of problems from the literature with reference results, obtained with
   !! the double precision version of ODRPACK95 on a Cray YMP or on an Intel X86 (Linux).

   use iso_fortran_env, only: dp => real64
   use odrpack, only: odr, odrpack_model, workspace_dimensions
   use test_solution_m, only: fcn, set_inputs, n, m, q, np, beta, x, y, delta, ifixb, ifixx, &
                              lower, upper, we, wd, sclb, scld, stpb, stpd
   use test_utils, only: check, rwork_locations, pos_lrwkmin, pos_wss
   implicit none

   integer, parameter :: ncases = 23
   real(dp), parameter :: eps = epsilon(1.0_dp)
   ! Norm of BETA and weighted sum of squares
   real(dp), parameter :: reference(2, ncases) = &
                          reshape([ &
                           2.7627331957802569E+04_dp, 7.5326395690229189E-04_dp, &
                           2.7627326301436729E+04_dp, 7.5384677226871314E-04_dp, &
                           1.0699441000000000E+09_dp, 1.2128085932560563E-05_dp, &
                           1.0699441000000000E+09_dp, 5.4520846337906056E-07_dp, &
                           1.4269881563772586_dp, 1.0847286871274322_dp, &
                           4.2613218295139790_dp, 1.4779672103984207E-02_dp, &
                           4.2612723071428888_dp, 1.4779661254653744E-02_dp, &
                           4.3714873179097452E+01_dp, 1.1444194744082861E-03_dp, &
                           3.0990488493768487_dp, 8.8247088637838506E-02_dp, &
                           9.4699178367399330_dp, 4.2053892155881045E-01_dp, &
                           3.9509492530276823E+01_dp, 6.6518387508349107E+01_dp, &
                           3.9509492530276823E+01_dp, 6.6518387508349107E+01_dp, &
                           1.4142135623730949_dp, 5.2508259266082773E-26_dp, &
                           1.4142135623730949_dp, 8.1590816006963015E-26_dp, &
                           1.4732785092495839_dp, 8.9649849800917704E-03_dp, &
                           2.0012246250733574E+02_dp, 0.0000000000000000_dp, &
                           2.0000999975001250E+02_dp, 0.0000000000000000_dp, &
                           1.4142135623730949_dp, 5.8162778093837425E-26_dp, &
                           2.0006249023742558E+02_dp, 4.5682369474821523E+30_dp, &
                           2.0006249023742558E+02_dp, 1.8485252094102569E+05_dp, &
                           2.0006249023742558E+02_dp, 1.8485252094102569E+05_dp, &
                           2.7313000567495327_dp, 1.2157741690090460_dp, &
                           2.6757573042093874_dp, 5.1744845050196303E-02_dp], &
                          [2, ncases])
   integer, parameter :: info_reference(ncases) = &
                         [1, 1, 3, 1, 1, 4, 1, 1, 2, 1, 1023, 40100, 2, 2, 1, 90100, 91000, 2, &
                          90010, 90020, 90010, 1, 1]

   type(odrpack_model) :: model
   real(dp), allocatable :: rwork(:), beta_last(:), beta_start(:)
   integer, allocatable :: iwork(:)
   real(dp) :: taufac, sstol, partol
   integer :: i, icase, job, maxit, iprint, info, lun, lrwork, liwork, idx(pos_lrwkmin)
   logical :: isodr, short

   model%fcn => fcn
   open (newunit=lun, status='scratch')

   do icase = 1, ncases

      ! Negative values stand for the default values
      taufac = -1.0_dp
      sstol = -1.0_dp
      partol = -1.0_dp
      maxit = -1
      short = .false.
      iprint = 2112

      select case (icase)
      case (1)
         ! Simple ODR problem with analytic derivatives
         call set_inputs(5)
         job = 00020
         short = .true.

      case (2)
         ! Simple OLS problem with forward difference derivatives
         call set_inputs(5)
         job = 00002
         short = .true.

      case (3)
         ! Fixed parameters, for a poorly scaled OLS problem with analytic derivatives, which are
         ! not checked
         call set_inputs(3)
         ifixb = [1, 1, 1, 0, 1, 0, 0, 0, 0]
         job = 00042

      case (4)
         ! Weights, for a poorly scaled ODR problem with analytic derivatives, which are not
         ! checked. Continues from where case 3 left off
         beta_last = beta
         call set_inputs(3, full=.true.)
         beta = beta_last
         wd(:, 1, 1) = (0.01_dp/abs(x(:, 1)))**2
         we = 1.0_dp
         we(28, 1, 1) = 0.0_dp
         ifixb = [1, 1, 1, 0, 1, 1, 1, 0, 0]
         job = 00030
         iprint = 2232

      case (5)
         ! Initialized DELTA, user-supplied scales, and a model that rejects some values of BETA,
         ! for an ODR problem with analytic derivatives
         call set_inputs(1)
         job = 01020
         scld = 2.0_dp
         sclb = [0.2_dp, 1.0_dp]
         delta(20:21, 1) = beta(1)/y(20:21, 1) + beta(2) - x(20:21, 1)

      case (6)
         ! Strict stopping tolerances, for an unscaled ODR problem with analytic derivatives
         call set_inputs(4)
         job = 00020
         sstol = 100*eps
         partol = eps
         maxit = 2

      case (7)
         ! Restart of case 6
         job = 20220
         sstol = 100*eps
         partol = eps
         maxit = 50

      case (8)
         ! First step restricted by TAUFAC, for an ODR problem with central difference derivatives
         call set_inputs(6)
         job = 00210
         taufac = 0.01_dp

      case (9)
         ! Implicit ODR problem with forward difference derivatives, and covariance matrix
         ! computed with new derivatives
         call set_inputs(7)
         job = 00001
         partol = eps**(1.0_dp/3.0_dp)

      case (10)
         ! Two responses, initialized DELTA, fixed elements of X, and weights, for an ODR problem
         ! with central difference derivatives
         call set_inputs(8, full=.true.)
         do i = 1, n
            ! The first decade of frequencies is fixed
            ifixx(i, 1) = merge(0, 1, x(i, 1) < 100.0_dp)
            if (x(i, 1) <= 150.0_dp) then
               delta(i, 1) = 0.0_dp
            elseif (x(i, 1) <= 1.0e3_dp) then
               delta(i, 1) = 25.0_dp
            elseif (x(i, 1) <= 1.0e4_dp) then
               delta(i, 1) = 560.0_dp
            elseif (x(i, 1) <= 1.0e5_dp) then
               delta(i, 1) = 9500.0_dp
            else
               delta(i, 1) = 144000.0_dp
            end if
            we(i, :, :) = reshape([559.6_dp, -1634.0_dp, -1634.0_dp, 8397.0_dp], [q, q])
            if (any(abs(x(i, 1) - [100.0_dp, 150.0_dp]) <= 0.0_dp)) we(i, :, :) = 0.0_dp
         end do
         wd(:, 1, 1) = 1.0e-4_dp/x(:, 1)**2
         job = 00210

      case (11)
         ! Detection of questionable derivatives, for an OLS problem
         call set_inputs(6)
         job = 00022

      case (12)
         ! Detection of wrong derivatives, for an ODR problem
         call set_inputs(6)
         job = 00020

      case (13, 18)
         ! Parameters start at a bound, move away, hit a bound, move away, and find the minimum,
         ! with forward (13) and central (18) differences
         call set_inputs(9)
         job = merge(00000, 00010, icase == 13)
         maxit = 100
         beta = [200.0_dp, 5.0_dp]
         lower = [0.1_dp, 0.0_dp]
         upper = [200.0_dp, 5.0_dp]

      case (14)
         ! Bounds that are never hit
         call set_inputs(9)
         job = 00000
         maxit = 100
         lower = [0.0_dp, 0.0_dp]
         upper = [400.0_dp, 6.0_dp]

      case (15)
         ! Minimum at a bound
         call set_inputs(9)
         job = 00000
         maxit = 1000
         beta = [200.0_dp, 3.0_dp]
         lower = [1.1_dp, 0.0_dp]
         upper = [400.0_dp, 6.0_dp]

      case (16)
         ! Starting values out of bounds
         call set_inputs(9)
         job = 00000
         maxit = 1000
         beta = [200.0_dp, 7.0_dp]
         lower = [1.1_dp, 0.0_dp]
         upper = [200.0_dp, 5.0_dp]

      case (17)
         ! Lower bound greater than the upper bound
         call set_inputs(9)
         job = 00000
         maxit = 1000
         beta = [200.0_dp, 2.0_dp]
         lower = [10.0_dp, 0.0_dp]
         upper = [2.0_dp, 5.0_dp]

      case (19)
         ! Bounds too narrow. The parameters start at a bound
         call set_inputs(9)
         job = 00010
         maxit = 100
         beta = [200.0_dp, 5.0_dp]
         lower = [beta(1) - 400*beta(1)*eps + beta(1)*eps, beta(2)]
         upper = [beta(1), beta(2) + 400*beta(2)*eps - beta(2)*eps]

      case (20)
         ! Bounds wide enough to estimate the precision of the model, but too narrow for the
         ! finite differences. The parameters start at a bound
         call set_inputs(9)
         job = 00000
         maxit = 100
         beta = [-200.0_dp, -5.0_dp]
         lower = [beta(1) + 400*beta(1)*eps, beta(2)]
         upper = [beta(1), beta(2) - 400*beta(2)*eps]

      case (21)
         ! Bounds too narrow for forward differences. The parameters start at a bound
         call set_inputs(9)
         job = 00000
         maxit = 100
         beta = [-200.0_dp, -5.0_dp]
         lower = [beta(1) + beta(1)*eps, beta(2)]
         upper = [beta(1), beta(2) - beta(2)*eps]

      case (22, 23)
         ! First parameter fixed, with (22) and without (23) bounds. The bounds on the first
         ! parameter exclude the correct value of the second one, to check that they are not mixed
         ! up when the parameters are packed
         call set_inputs(10)
         job = 00010
         maxit = 100
         beta = [2.5_dp, 1.5_dp]
         ifixb = [0, 1]
         if (icase == 22) then
            lower = [2.5_dp, 1.1_dp]
            upper = [10.0_dp, 5.0_dp]
         end if
      end select

      ! A restart needs the previous work arrays
      if (job < 10000) then
         isodr = mod(job, 10) <= 1
         call workspace_dimensions(n, m, q, np, isodr, lrwork, liwork)
         if (allocated(rwork)) deallocate (rwork, iwork)
         allocate (rwork(lrwork), iwork(liwork))
      end if

      beta_start = beta
      if (short) then
         call odr(model, n, m, q, np, beta, y, x, delta=delta, job=job, iprint=iprint, &
                  lunerr=lun, lunrpt=lun, rwork=rwork, iwork=iwork, info=info)
      else
         call odr(model, n, m, q, np, beta, y, x, delta=delta, we=we, wd=wd, ifixb=ifixb, &
                  ifixx=ifixx, job=job, ndigit=-1, taufac=taufac, sstol=sstol, partol=partol, &
                  maxit=maxit, iprint=iprint, lunerr=lun, lunrpt=lun, stpb=stpb, stpd=stpd, &
                  sclb=sclb, scld=scld, rwork=rwork, iwork=iwork, lower=lower, upper=upper, &
                  info=info)
      end if

      call check_case()
   end do

   close (lun)
   ! Not freed automatically at the end of a main program, which Valgrind would report
   deallocate (rwork, iwork, beta_last, beta_start)

contains

   subroutine check_case()
   !! Compare the results with the reference, to within the stopping tolerances. After an error, the
   !! starting values must be returned.

      integer :: last, last_reference

      if (info_reference(icase) >= 10000) then
         call check(info == info_reference(icase), label('info'), info)
         call check(all(abs(beta - beta_start) <= 0.0_dp), label('starting values unchanged'), info)
         return
      end if

      ! Which of the convergence criteria (1, 2 or 3) is met first depends on rounding, but all
      ! other digits must agree
      last = mod(info, 10)
      last_reference = mod(info_reference(icase), 10)
      call check(info/10 == info_reference(icase)/10 .and. last >= 1 .and. last <= 4 .and. &
                 ((last == 4) .eqv. (last_reference == 4)), label('info'), info)

      ! Compare the quantity that converged or, at the iteration limit, both quantities
      idx = rwork_locations(n, m, q, np, size(we, 1), size(we, 2), isodr)
      if (last == 1 .or. last == 3) then
         call compare('sum of squares', rwork(idx(pos_wss)), reference(2, icase), &
                      merge(sqrt(eps), sstol, sstol < 0.0_dp))
      end if
      if (last == 2 .or. last == 3) then
         call compare('norm of beta', norm2(beta), reference(1, icase), &
                      merge(eps**(2.0_dp/3.0_dp), partol, partol < 0.0_dp))
      end if
      if (last == 4) then
         call compare('sum of squares', rwork(idx(pos_wss)), reference(2, icase), sqrt(eps))
         call compare('norm of beta', norm2(beta), reference(1, icase), sqrt(eps))
      end if

   end subroutine check_case

   subroutine compare(name, value, expected, tol)
   !! Check the relative difference between a value and its reference.

      character(len=*), intent(in) :: name
      real(dp), intent(in) :: value, expected, tol
      logical :: passed

      passed = abs(value - expected) <= tol*expected
      if (.not. passed) write (*, *) name, ': ', value, ', expected: ', expected
      call check(passed, label(name), info)

   end subroutine compare

   function label(name) result(res)
   !! Description of a check for the current case.

      character(len=*), intent(in) :: name
      character(len=40) :: res

      write (res, '("case ", i0, ", ", a)') icase, name

   end function label

end program test_solution
