!*****************************************************************************************
!>
!  Check that a segment's final state is the same whether it is propagated alone
!  ([[propagate_segment]], as in a function evaluation) or with its state transition
!  matrix ([[propagate_segment_stm]], as with `func_with_stm`), at the initial guess of
!  a config. A reference is the plain propagation with the tolerances divided by
!  `ref_factor`. Differences are the largest over all the segments (inertial
!  position, km).
!
!  Usage (from the halo root directory, e.g. in a quad build):
!
!    fpm test stm_consistency_test --profile release --flag "-fopenmp -DREAL128" -- config.json [n_revs] [ref_factor]

    program stm_consistency_test

    use halo_module
    use halo_kinds_module, only: wp

    implicit none

    type(my_solver_type) :: solver, ref
    real(wp),dimension(:),allocatable :: x, xr
    real(wp),dimension(:,:),allocatable :: xf_plain, xf_plain2, xf_stm, xf_ref
    character(len=1024) :: arg
    character(len=:),allocatable :: config
    integer :: i, n_segs, n_revs
    real(wp) :: ref_factor

    call get_command_argument(1, arg); config = trim(arg)
    n_revs = 2
    if (command_argument_count() >= 2) then
        call get_command_argument(2, arg); read(arg,*) n_revs
    end if
    ref_factor = 1.0e4_wp
    if (command_argument_count() >= 3) then
        call get_command_argument(3, arg); read(arg,*) ref_factor
    end if

    call solver%read_config_file(config)
    solver%mission%n_revs = n_revs
    if (allocated(solver%mission%initial_guess_from_file)) solver%mission%initial_guess_from_file = ''
    call solver%mission%init(x)
    n_segs = size(solver%mission%segs)
    allocate(xf_plain(6,n_segs), xf_plain2(6,n_segs), xf_stm(6,n_segs), xf_ref(6,n_segs))

    write(*,'(A,1P,3E10.2)') ' rtol, atol, stm_rtol: ', solver%mission%rtol, solver%mission%atol, solver%mission%stm_rtol

    call solver%mission%put_x_in_segments(x)
    do i = 1, n_segs
        call solver%mission%segs(i)%propagate()
        call solver%mission%segs(i)%get_outputs(xf=xf_plain(:,i))
        call solver%mission%segs(i)%propagate_stm()
        call solver%mission%segs(i)%get_outputs(xf=xf_stm(:,i))
        call solver%mission%segs(i)%propagate()
        call solver%mission%segs(i)%get_outputs(xf=xf_plain2(:,i))
    end do

    ! the reference: plain, with tighter tolerances, at the same x
    call ref%read_config_file(config)
    ref%mission%n_revs = n_revs
    if (allocated(ref%mission%initial_guess_from_file)) ref%mission%initial_guess_from_file = ''
    ref%mission%rtol = solver%mission%rtol / ref_factor
    ref%mission%atol = solver%mission%atol / ref_factor
    call ref%mission%init(xr)
    ref%mission%xscale = solver%mission%xscale
    ref%mission%xoffset = solver%mission%xoffset
    call ref%mission%put_x_in_segments(x)
    do i = 1, n_segs
        call ref%mission%segs(i)%propagate()
        call ref%mission%segs(i)%get_outputs(xf=xf_ref(:,i))
    end do

    write(*,'(A,1P,E12.3)') ' max |plain - plain again| (km): ', maxval(abs(xf_plain(1:3,:)-xf_plain2(1:3,:)))
    write(*,'(A,1P,E12.3)') ' max |stm - plain|        (km): ', maxval(abs(xf_stm(1:3,:)-xf_plain(1:3,:)))
    write(*,'(A,1P,E12.3)') ' max |plain - reference|  (km): ', maxval(abs(xf_plain(1:3,:)-xf_ref(1:3,:)))
    write(*,'(A,1P,E12.3)') ' max |stm - reference|    (km): ', maxval(abs(xf_stm(1:3,:)-xf_ref(1:3,:)))

    end program stm_consistency_test
!*****************************************************************************************
