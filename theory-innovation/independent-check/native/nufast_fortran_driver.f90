program nufast_fortran_driver
    implicit none
    ! cpu_time is used for high-resolution per-call timing on this host
    external :: Probability_Matter_LBL
    real :: L, E, rho, Ye, s12sq, s13sq, s23sq, delta, dm21, dm31
    real :: probs(3, 3)
    real :: sink, block_ns(21), tmp
    integer :: N_Newton, n_repeat, n_blocks, i, j, block
    real :: ns, start_cpu, end_cpu

    read(*, *) L, E, rho, Ye, s12sq, s13sq, s23sq, delta, dm21, dm31, N_Newton, n_repeat, n_blocks
    sink = 0.0
    do block = 1, n_blocks
        call cpu_time(start_cpu)
        do i = 1, n_repeat
            call Probability_Matter_LBL(s12sq, s13sq, s23sq, delta, dm21, dm31, L, E, rho, Ye, N_Newton, probs)
            sink = sink + probs(1, 1) + probs(2, 1)
        end do
        call cpu_time(end_cpu)
        ns = (end_cpu - start_cpu) * 1.0e9 / real(n_repeat)
        block_ns(block) = ns
    end do
    call Probability_Matter_LBL(s12sq, s13sq, s23sq, delta, dm21, dm31, L, E, rho, Ye, N_Newton, probs)
    write(*, '(A,I0)') 'method nufast_fortran_N', N_Newton
    do i = 1, 3
        do j = 1, 3
            write(*, '(A,I0,1X,I0,1X,ES24.17)') 'P ', i-1, j-1, probs(i, j)
        end do
    end do
    call sort_array(block_ns, n_blocks)
    write(*, '(A,ES24.17)') 'time_ns_mean ', sum(block_ns(1:n_blocks)) / real(n_blocks)
    write(*, '(A,ES24.17)') 'time_ns_median ', quantile(block_ns, n_blocks, 0.5)
    write(*, '(A,ES24.17)') 'time_ns_p10 ', quantile(block_ns, n_blocks, 0.1)
    write(*, '(A,ES24.17)') 'time_ns_p90 ', quantile(block_ns, n_blocks, 0.9)
    write(*, '(A,ES24.17)') 'sink ', sink

contains
    subroutine sort_array(a, n)
        real, intent(inout) :: a(:)
        integer, intent(in) :: n
        integer :: ii, jj
        real :: key
        do ii = 2, n
            key = a(ii)
            jj = ii - 1
            do while (jj >= 1)
                if (a(jj) <= key) exit
                a(jj + 1) = a(jj)
                jj = jj - 1
            end do
            a(jj + 1) = key
        end do
    end subroutine sort_array

    function quantile(a, n, q) result(value)
        real, intent(in) :: a(:)
        integer, intent(in) :: n
        real, intent(in) :: q
        real :: value, lo, hi, pos
        integer :: ilo, ihi
        pos = q * real(n - 1)
        ilo = int(floor(pos)) + 1
        ihi = int(ceiling(pos)) + 1
        if (ihi > n) ihi = n
        if (ilo < 1) ilo = 1
        lo = a(ilo)
        hi = a(ihi)
        value = lo + (hi - lo) * (pos - floor(pos))
    end function quantile
end program nufast_fortran_driver
