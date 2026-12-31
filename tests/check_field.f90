! Checks the field of tests/example (Gaussian marginal and correlation, average 100,
! variance 25, corrL 10 m, step 2 m): complete file, moments and correlation length.
! With a second file, checks only that both have the same field.
program check_field
    use hdf5
    implicit none
    character(len=1024) :: path
    double precision, allocatable :: f(:,:,:), f2(:,:,:)
    double precision :: avg, var, R(3), expected
    double precision, parameter :: PI = 3.1415926535898d0, corrL = 10d0, lag = 4d0
    integer :: err, n(3)
    integer, parameter :: s = 2 !lag, in steps

    call get_command_argument(1, path)
    call h5open_f(err)
    call read_field(f)
    n = shape(f)

    if(command_argument_count() > 1) then
        call get_command_argument(2, path)
        call read_field(f2)
        if(any(shape(f2) /= n)) error stop "different sizes"
        write(*,*) "max difference = ", maxval(abs(f - f2))
        if(.not. maxval(abs(f - f2)) < 1d-9) error stop "different fields"
        stop
    end if

    avg = sum(f)/size(f)
    f   = f - avg
    var = sum(f**2)/size(f)
    R(1) = sum(f(:n(1)-s,:,:)*f(1+s:,:,:))/(dble(n(1)-s)*n(2)*n(3)*var)
    R(2) = sum(f(:,:n(2)-s,:)*f(:,1+s:,:))/(dble(n(2)-s)*n(1)*n(3)*var)
    R(3) = sum(f(:,:,:n(3)-s)*f(:,:,1+s:))/(dble(n(3)-s)*n(1)*n(2)*var)
    expected = exp(-PI*(lag/corrL)**2)

    write(*,*) "average, variance   = ", avg, var
    write(*,*) "R(4 m) in x, y, z   = ", R
    write(*,*) "expected            = ", expected
    if(abs(avg - 100d0) > 1d-6 .or. abs(var - 25d0) > 1d-6) error stop "wrong average/variance"
    !With the old corrL error (1.82x) R would be 0.86
    if(any(abs(R - expected) > 0.08d0)) error stop "wrong correlation length"
    write(*,*) "OK"

contains

    subroutine read_field(f)
        double precision, allocatable, intent(out) :: f(:,:,:)
        integer(HID_T) :: file_id, dset_id, space_id
        integer(HSIZE_T), dimension(3) :: dims, maxdims

        call h5fopen_f(trim(path), H5F_ACC_RDONLY_F, file_id, err)
        if(err /= 0) error stop "cannot open the file"
        call h5dopen_f(file_id, "samples", dset_id, err)
        call h5dget_space_f(dset_id, space_id, err)
        call h5sget_simple_extent_dims_f(space_id, dims, maxdims, err)
        allocate(f(dims(1),dims(2),dims(3)))
        call h5dread_f(dset_id, H5T_NATIVE_DOUBLE, f, dims, err)
        if(err /= 0) error stop "cannot read the samples"
    end subroutine read_field
end program check_field
