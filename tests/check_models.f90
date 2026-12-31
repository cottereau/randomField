! Every correlation model x every first-order marginal, with the real "randomField" program (FFT).
!   check_models prepare <nDim> : writes RF_main_input and the mesh/gen inputs in the current folder
!   check_models check   <nDim> : checks the generated fields and writes fortran_fields_<nDim>d.h5,
!                                 the file read by the scripts of MATLAB/
! Correlation: measured on Gaussian fields (average over seeds) against the exact function.
! Marginal   : the same seed gives the same underlying Gaussian field g, so each point x must
!              satisfy F(x) = Phi(g), F being the prescribed cumulative distribution.
program check_models
    use hdf5
    use constants_RF, only : cm_GAUSSIAN, cm_COS, cm_KARMAN, cm_EXPONENTIAL, cm_POWERLAW, cm_LOWPASS, &
                             cm_TRIANGULAR, cm_MONODISPERSE, fom_GAUSSIAN, fom_LOGNORMAL, fom_GAMMA, &
                             fom_WEIBULL, fom_UNIFORM
    use spectra_RF, only : eval_monodisperse_psd
    use rosemblat, only : solve_weibull_params
    implicit none

    integer, parameter :: nMod = 8, nPdf = 5
    double precision, parameter :: PI = 3.141592653589793d0
    character(len=12), parameter :: modName(nMod) = [character(len=12) :: "gaussian", "cosine", "karman", &
        "exponential", "powerlaw", "lowpass", "triangular", "monodisperse"]
    character(len=9), parameter :: pdfName(nPdf) = [character(len=9) :: "gaussian", "lognormal", "gamma", "weibull", "uniform"]
    double precision, parameter :: pdfAvg(nPdf) = [100d0, 50d0, 40d0, 60d0, 80d0]
    double precision, parameter :: pdfVar(nPdf) = [225d0, 100d0, 64d0, 144d0, 75d0]
    double precision, parameter :: corrL(3) = [10d0, 15d0, 12d0]      !Different in each direction
    double precision, parameter :: eta = 0.3d0, diam = 0.8d0          !Not the default values. Hurst = 1.5
    double precision, parameter :: tolCorr(2:3) = [0.12d0, 0.12d0], tolPdf = 1d-6

    character(len=32) :: arg
    integer :: nDim, nSeeds, ppc
    double precision :: length    !Size of the domain, in correlation lengths

    call get_command_argument(2, arg); read(arg,*) nDim
    if(nDim == 2) then
        nSeeds = 8; ppc = 10; length = 20d0
    else
        nSeeds = 4; ppc = 6; length = 10d0
    end if
    call get_command_argument(1, arg)
    if(arg == "prepare") call prepare()
    if(arg == "check") call check()

contains

    function caseName(m, p, s) result(name)
        integer, intent(in) :: m, p, s
        character(len=64) :: name
        write(name,'(4A,I0)') trim(modName(m)), "_", trim(pdfName(p)), "_", s
    end function caseName

    !-------------------------------------------------------------------------------------------
    subroutine prepare()
        integer :: m, p, s, n, i

        n = 0
        open(10, file="RF_main_input")
        write(10,'(A)') "$application 1", "$timeFolder 0", "$calculateCorrL 1", "$deleteSampleAfterStatistics 0"
        write(10,'(A,I0)') "$nSamples ", nMod*(nSeeds + nPdf - 1)
        open(11, file="mesh")
        write(11,'(A,I0)') "$$nDim ", nDim
        write(11,'(A)') "$$meshMod 1", "$Min $Max $pointsPerCorrL"
        do i = 1, nDim
            write(11,'(2F12.4,I4)') 0d0, length*corrL(i), ppc
        end do
        close(11)
        do m = 1, nMod
            do p = 1, nPdf
                do s = 1, merge(nSeeds, 1, p == 1)
                    n = n + 1
                    write(10,'(A,I0,A)') "$mesh_input_", n, ' "./mesh"'
                    write(10,'(A,I0,3A)') "$gen_input_", n, ' "./', trim(caseName(m,p,s)), '"'
                    write(10,'(A,I0,A)') "$out_folder_", n, ' "./results"'
                    write(10,'(A,I0,3A)') "$out_name_", n, ' "', trim(caseName(m,p,s)), '"'
                    open(11, file=trim(caseName(m,p,s)))
                    write(11,'(A,I0)') "$$nDim ", nDim, "$$Nmc ", 1, "$$corrMod ", m, "$$margiFirst ", p, &
                                       "$$localizationLevel ", 1, "$$method ", 4, "$$seedStart ", s
                    write(11,'(A,3I3)') "$nFields ", [(1, i=1,nDim)]
                    write(11,'(A,3F8.2)') "$corrL ", corrL(1:nDim)
                    write(11,'(A,3F8.2)') "$overlap ", [(1d0, i=1,nDim)]
                    write(11,'(A,F8.2)') "$$fieldAvg ", pdfAvg(p), "$$fieldVar ", pdfVar(p)
                    if(m == cm_KARMAN) write(11,'(A)') "$$hurst_nu 1.5"
                    if(m == cm_MONODISPERSE) write(11,'(A,F8.2)') "$$sphere_eta ", eta, "$$sphere_D ", diam
                    close(11)
                end do
            end do
        end do
        close(10)
    end subroutine prepare

    !-------------------------------------------------------------------------------------------
    subroutine check()
        double precision, allocatable :: f(:,:,:), g(:,:,:), R(:,:), theo(:,:), lag(:,:), fields(:,:,:,:)
        integer(HID_T) :: fid, gid
        integer :: m, p, s, d, k, nLag, err, n(3), nFail
        double precision :: e, avg, var, errCorr
        character(len=6) :: verdict

        nFail = 0
        nLag = 2*ppc
        allocate(R(0:nLag,nDim), theo(0:nLag,nDim), lag(0:nLag,nDim))
        call h5open_f(err)
        write(arg,'(A,I0,A)') "fortran_fields_", nDim, "d.h5"
        call h5fcreate_f(trim(arg), H5F_ACC_TRUNC_F, fid, err)
        write(*,'(/,A,I0,A)') "CORRELATION MODELS ", nDim, "D (lags from 0 to 2 corrL)"
        write(*,'(A)') " model         max |R - exact|"

        call h5gcreate_f(fid, "correlation", gid, err)
        do m = 1, nMod
            R = 0d0
            do s = 1, nSeeds
                call readField(m, 1, s, f)
                n = shape(f)
                f = f - sum(f)/size(f)
                do d = 1, nDim
                    do k = 0, nLag
                        select case(d)
                            case(1); e = sum(f(:n(1)-k,:,:)*f(1+k:,:,:))/(dble(n(1)-k)*n(2)*n(3))
                            case(2); e = sum(f(:,:n(2)-k,:)*f(:,1+k:,:))/(dble(n(2)-k)*n(1)*n(3))
                            case(3); e = sum(f(:,:,:n(3)-k)*f(:,:,1+k:))/(dble(n(3)-k)*n(1)*n(2))
                        end select
                        R(k,d) = R(k,d) + e/(sum(f**2)/size(f))/nSeeds
                    end do
                end do
            end do
            do d = 1, nDim
                do k = 0, nLag
                    lag(k,d) = k*corrL(d)/ppc
                    if(m == cm_COS) then !A single mode, the 6th one: 5 half waves along the first direction
                        theo(k,d) = merge(cos(5d0*PI*k/n(1)), 1d0, d == 1)
                    else
                        theo(k,d) = exactR(m, dble(k)/ppc)
                    end if
                end do
            end do
            errCorr = maxval(abs(R - theo))
            verdict = "OK"
            if(.not. errCorr < tolCorr(nDim)) verdict = "FAILED"
            if(verdict /= "OK") nFail = nFail + 1
            write(*,'(1X,A,F10.4,3X,A)') modName(m), errCorr, verdict
            call saveCorr(gid, trim(modName(m)), lag, R, theo)
        end do
        call h5gclose_f(gid, err)

        write(*,'(/,A,I0,A)') "MARGINALS ", nDim, "D (every point: |F(x) - Phi(g)|)"
        write(*,'(A)') " model        marginal   max |F - Phi|     average   (wanted)     variance   (wanted)"
        do m = 1, nMod
            call readField(m, 1, 1, g)
            g = (g - pdfAvg(1))/sqrt(pdfVar(1))
            if(m == cm_GAUSSIAN) allocate(fields(size(g,1),size(g,2),size(g,3),nPdf))
            do p = 1, nPdf
                call readField(m, p, 1, f)
                if(m == cm_GAUSSIAN) fields(:,:,:,p) = f
                e   = maxError(p, f, g)
                avg = sum(f)/size(f)
                var = sum((f-avg)**2)/size(f)
                verdict = "OK"
                if(.not. e < tolPdf) verdict = "FAILED"
                if(verdict /= "OK") nFail = nFail + 1
                write(*,'(1X,A,1X,A,ES12.2,2(3X,F10.3," (",F8.3,")"),3X,A)') &
                    modName(m), pdfName(p), e, avg, pdfAvg(p), var, pdfVar(p), verdict
            end do
        end do
        call saveFields(fid, fields)
        call h5fclose_f(fid, err)
        call h5close_f(err)

        if(nFail > 0) then
            write(*,'(/,I0,A)') nFail, " checks FAILED"
            error stop 1
        end if
        write(*,'(/,A)') "All the correlation models and marginals are OK"
    end subroutine check

    !-------------------------------------------------------------------------------------------
    ! Exact correlation at the distance r (in correlation lengths)
    !-------------------------------------------------------------------------------------------
    function exactR(m, r) result(val)
        integer, intent(in) :: m
        double precision, intent(in) :: r
        double precision :: val, x, k, w, num, den, kEnd, S
        integer :: i
        integer, parameter :: nk = 20000
        double precision, parameter :: aExp(3) = [2d0, 1.4142135623730951d0, 1.8171205928321397d0]

        val = 1d0
        if(r <= 0d0) return
        select case(m)
            case(cm_GAUSSIAN)
                val = exp(-PI*r**2)
            case(cm_KARMAN) !nu = 1.5
                if(nDim == 2) x = 2d0*sqrt(1.5d0)*r
                if(nDim == 3) x = (6d0*sqrt(PI)*gamma(3d0)/gamma(1.5d0))**(1d0/3d0)*r
                val = (1d0 + x)*exp(-x)
            case(cm_EXPONENTIAL)
                val = exp(-aExp(nDim)*r)
            case(cm_POWERLAW)
                x = r
                if(nDim == 3) x = (3d0*PI/4d0)**(1d0/3d0)*r
                val = 1d0/(1d0 + x**2)**2
            case(cm_LOWPASS)
                if(nDim == 2) val = 2d0*bessel_j1(2d0*r)/(2d0*r)
                x = 1.5d0*PI*r
                if(nDim == 3) val = 3d0*(sin(x) - x*cos(x))/x**3
            case(cm_TRIANGULAR, cm_MONODISPERSE) !Radial transform of the spectrum
                kEnd = merge(1.5d0*PI, 2d0*PI, nDim == 2)
                if(m == cm_MONODISPERSE) kEnd = 200d0
                num = 0d0; den = 0d0
                do i = 1, nk
                    k = (i - 0.5d0)*kEnd/nk
                    S = 1d0 - k/kEnd
                    if(m == cm_MONODISPERSE) S = eval_monodisperse_psd(k, nDim, eta, diam, .true.)
                    w = S*k**(nDim-1)
                    den = den + w
                    if(nDim == 2) num = num + w*bessel_j0(k*r)
                    if(nDim == 3) num = num + w*sin(k*r)/(k*r)
                end do
                val = num/den
        end select
    end function exactR

    !-------------------------------------------------------------------------------------------
    function maxError(p, f, g) result(e)
        integer, intent(in) :: p
        double precision, intent(in) :: f(:,:,:), g(:,:,:)
        double precision :: e, F1, a, b, s2, q, u
        integer :: i, j, k, stat
        external :: cumgam

        if(p == fom_LOGNORMAL) s2 = log(1d0 + pdfVar(p)/pdfAvg(p)**2)
        if(p == fom_WEIBULL) then
            call solve_weibull_params(pdfAvg(p), pdfVar(p), a, b, stat) !a: shape, b: scale
            if(abs(b*gamma(1d0+1d0/a) - pdfAvg(p)) > 1d-6 .or. &
               abs(b**2*(gamma(1d0+2d0/a) - gamma(1d0+1d0/a)**2) - pdfVar(p)) > 1d-5) error stop "Weibull parameters"
        end if
        e = 0d0
        do k = 1, size(f,3)
            do j = 1, size(f,2)
                do i = 1, size(f,1)
                    u = Phi(g(i,j,k))
                    select case(p)
                        case(fom_GAUSSIAN);  F1 = Phi((f(i,j,k) - pdfAvg(p))/sqrt(pdfVar(p)))
                        case(fom_LOGNORMAL); F1 = Phi((log(f(i,j,k)) - log(pdfAvg(p)) + s2/2d0)/sqrt(s2))
                        case(fom_GAMMA);     call cumgam(f(i,j,k)*pdfAvg(p)/pdfVar(p), pdfAvg(p)**2/pdfVar(p), F1, q)
                        case(fom_WEIBULL);   F1 = 1d0 - exp(-(f(i,j,k)/b)**a)
                        case(fom_UNIFORM);   F1 = 0.5d0 + (f(i,j,k) - pdfAvg(p))/sqrt(12d0*pdfVar(p))
                    end select
                    if(.not. abs(F1 - u) <= e) e = abs(F1 - u) !Written this way so that NaN is kept
                end do
            end do
        end do
    end function maxError

    pure function Phi(z)
        double precision, intent(in) :: z
        double precision :: Phi
        Phi = 0.5d0*erfc(-z/sqrt(2d0))
    end function Phi

    !-------------------------------------------------------------------------------------------
    subroutine readField(m, p, s, f)
        integer, intent(in) :: m, p, s
        double precision, allocatable, intent(inout) :: f(:,:,:)
        integer(HID_T) :: fid, did, sid
        integer(HSIZE_T) :: dims(3), maxdims(3)
        integer :: err

        call h5fopen_f("results/h5/"//trim(caseName(m,p,s))//".h5", H5F_ACC_RDONLY_F, fid, err)
        if(err /= 0) error stop "field not generated"
        call h5dopen_f(fid, "samples", did, err)
        call h5dget_space_f(did, sid, err)
        dims = 1
        call h5sget_simple_extent_dims_f(sid, dims(1:nDim), maxdims(1:nDim), err)
        if(allocated(f)) deallocate(f)
        allocate(f(dims(1),dims(2),dims(3)))
        call h5dread_f(did, H5T_NATIVE_DOUBLE, f, dims, err)
        call h5sclose_f(sid, err); call h5dclose_f(did, err); call h5fclose_f(fid, err)
    end subroutine readField

    !-------------------------------------------------------------------------------------------
    subroutine saveArray(loc, name, a, dims)
        integer(HID_T), intent(in) :: loc
        character(len=*), intent(in) :: name
        double precision, intent(in) :: a(*)
        integer, intent(in) :: dims(:)
        integer(HID_T) :: sid, did
        integer :: err
        call h5screate_simple_f(size(dims), int(dims,HSIZE_T), sid, err)
        call h5dcreate_f(loc, name, H5T_NATIVE_DOUBLE, sid, did, err)
        call h5dwrite_f(did, H5T_NATIVE_DOUBLE, a(1:product(dims)), int(dims,HSIZE_T), err)
        call h5dclose_f(did, err); call h5sclose_f(sid, err)
    end subroutine saveArray

    subroutine saveAttr(loc, name, val)
        integer(HID_T), intent(in) :: loc
        character(len=*), intent(in) :: name
        double precision, intent(in) :: val
        integer(HID_T) :: sid, aid
        integer :: err
        call h5screate_f(H5S_SCALAR_F, sid, err)
        call h5acreate_f(loc, name, H5T_NATIVE_DOUBLE, sid, aid, err)
        call h5awrite_f(aid, H5T_NATIVE_DOUBLE, val, [1_HSIZE_T], err)
        call h5aclose_f(aid, err); call h5sclose_f(sid, err)
    end subroutine saveAttr

    subroutine saveCorr(loc, name, lag, R, theo)
        integer(HID_T), intent(in) :: loc
        character(len=*), intent(in) :: name
        double precision, intent(in) :: lag(:,:), R(:,:), theo(:,:)
        integer(HID_T) :: gid
        integer :: err
        call h5gcreate_f(loc, name, gid, err)
        call saveArray(gid, "lag", lag, shape(lag))
        call saveArray(gid, "measured", R, shape(R))
        call saveArray(gid, "exact", theo, shape(theo))
        call h5gclose_f(gid, err)
    end subroutine saveCorr

    subroutine saveFields(fid, fields)
        integer(HID_T), intent(in) :: fid
        double precision, intent(in) :: fields(:,:,:,:)
        character(len=1), parameter :: xyz(3) = ["x", "y", "z"]
        double precision, allocatable :: x(:,:), y(:,:)
        integer(HID_T) :: gid
        integer :: p, d, i, err, n(4)

        n = shape(fields)
        do d = 1, nDim
            call saveAttr(fid, "N"//xyz(d), dble(n(d)))
            call saveAttr(fid, "L"//xyz(d), length*corrL(d))
        end do
        if(nDim == 2) then
            allocate(x(n(1),n(2)), y(n(1),n(2)))
            do i = 1, n(1); x(i,:) = (i-1)*corrL(1)/ppc; end do
            do i = 1, n(2); y(:,i) = (i-1)*corrL(2)/ppc; end do
            call saveArray(fid, "grid_x", x, n(1:2))
            call saveArray(fid, "grid_y", y, n(1:2))
        end if
        do p = 1, nPdf
            call h5gcreate_f(fid, trim(pdfName(p)), gid, err)
            call saveArray(gid, "field", fields(:,:,:,p), n(1:nDim))
            call saveAttr(gid, "target_mean", pdfAvg(p))
            call saveAttr(gid, "target_var", pdfVar(p))
            call h5gclose_f(gid, err)
        end do
    end subroutine saveFields

end program check_models
