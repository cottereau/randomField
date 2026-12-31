program test_all_correlations
    use mpi
    use constants_RF
    use type_RF
    use type_MESH
    use spectra_RF
    use randomFieldND
    use ieee_arithmetic
    implicit none

    integer :: ierr, rank, nprocs
    integer :: mod_idx, d
    double precision, dimension(3) :: kMax
    double precision, dimension(3) :: corrL
    type(RF) :: test_rdf
    type(MESH) :: test_msh
    integer, dimension(8) :: models = [cm_GAUSSIAN, cm_COS, cm_KARMAN, cm_EXPONENTIAL, &
                                       cm_POWERLAW, cm_LOWPASS, cm_TRIANGULAR, cm_MONODISPERSE]
    character(len=20), dimension(8) :: model_names = [ &
        "Gaussian      ", "Cosine        ", "von Karman    ", "Exponential   ", &
        "Power Law     ", "Low Pass      ", "Triangular    ", "Monodisperse  "]
    logical :: all_tests_passed = .true.
    double precision :: k_val, psd_val, s0_theory, s0_actual
    double precision :: eta, diam
    integer :: n_steps
    double precision, dimension(:), allocatable :: kgrid, psdgrid
    integer :: i, j
    double precision :: mean_val, var_val

    call MPI_INIT(ierr)
    call MPI_COMM_RANK(MPI_COMM_WORLD, rank, ierr)
    call MPI_COMM_SIZE(MPI_COMM_WORLD, nprocs, ierr)

    if (rank == 0) then
        write(*,*) "================================================================"
        write(*,*) "  COMPREHENSIVE TEST SUITE FOR CORRELATION MODELS (1D, 2D, 3D)  "
        write(*,*) "================================================================"
    end if

    ! -------------------------------------------------------------
    ! TEST 1: kMax validation across all 8 models and dimensions 1, 2, 3
    ! -------------------------------------------------------------
    if (rank == 0) write(*,*) "--> TEST 1: Checking set_kMaxND across 1D, 2D, 3D..."
    do mod_idx = 1, 8
        do d = 1, 3
            kMax = 0.0d0
            call set_kMaxND(models(mod_idx), kMax(1:d), hurst_nu_in=0.5d0, sphere_D_in=1.0d0)
            if (any(kMax(1:d) <= 0.0d0) .or. any(ieee_is_nan(kMax(1:d)))) then
                if (rank == 0) write(*,*) "FAILED: kMax non-positive or NaN for model ", &
                    trim(model_names(mod_idx)), " dim=", d, " kMax=", kMax(1:d)
                all_tests_passed = .false.
            else
                if (rank == 0) write(*,'(A,A,A,I1,A,3(F8.3))') "  [OK] Model: ", &
                    trim(model_names(mod_idx)), " (dim=", d, ") kMax = ", kMax(1:d)
            end if
        end do
    end do

    ! -------------------------------------------------------------
    ! TEST 2: Monodisperse Sphere Wertheim-Thiele & Verlet-Weis PSD
    ! -------------------------------------------------------------
    if (rank == 0) then
        write(*,*) ""
        write(*,*) "--> TEST 2: Monodisperse Sphere Percus-Yevick & Verlet-Weis..."
        diam = 1.0d0
        ! Test moderate packing (eta = 0.2)
        eta = 0.20d0
        s0_theory = (1.0d0 - eta)**4 / ((1.0d0 + 2.0d0*eta)**2)
        psd_val = eval_monodisperse_psd(1d-5, 3, eta, diam, .false.)
        if (rank == 0) write(*,'(A,F8.4,A,ES12.4,A,ES12.4)') &
            "  Packing eta=0.2 (PY): S(0) theory = ", s0_theory, " PSD(0) = ", psd_val

        ! Test high packing (eta = 0.45) with Verlet-Weis
        eta = 0.45d0
        psd_val = eval_monodisperse_psd(1d-5, 3, eta, diam, .true.)
        if (rank == 0) write(*,'(A,F8.4,A,ES12.4)') &
            "  Packing eta=0.45 (Verlet-Weis): PSD(0) = ", psd_val
        if (psd_val < 0.0d0 .or. ieee_is_nan(psd_val)) then
            write(*,*) "FAILED: Verlet-Weis PSD negative or NaN!"
            all_tests_passed = .false.
        else
            write(*,*) "  [OK] Verlet-Weis PSD is non-negative and finite at high density"
        end if

        ! Verlet-Weis spectrum against values from an independent numerical integration of the tail
        psd_val = eval_monodisperse_psd(2d0, 3, 0.3d0, 1.5d0, .true.)/eval_monodisperse_psd(0.5d0, 3, 0.3d0, 1.5d0, .true.)
        if (abs(psd_val - 0.672221d0) > 1d-5) then
            write(*,*) "FAILED: Verlet-Weis spectrum, S(2)/S(0.5) = ", psd_val, " instead of 0.672221"
            all_tests_passed = .false.
        end if

        ! Sweep wavenumbers and verify positivity
        n_steps = 200
        allocate(kgrid(n_steps), psdgrid(n_steps))
        do i = 1, n_steps
            kgrid(i) = dble(i) * 25.0d0 / dble(n_steps)
            psdgrid(i) = eval_monodisperse_psd(kgrid(i), 3, 0.35d0, 1.0d0, .true.)
            if (psdgrid(i) < 0.0d0 .or. ieee_is_nan(psdgrid(i))) then
                write(*,*) "FAILED: Monodisperse PSD negative or NaN at k=", kgrid(i)
                all_tests_passed = .false.
                exit
            end if
        end do
        if (all_tests_passed) write(*,*) "  [OK] Monodisperse 3D spectrum strictly non-negative over k in [0, 25]"
        deallocate(kgrid, psdgrid)
    end if

    ! -------------------------------------------------------------
    ! TEST 3: Von Karman PSD across different Hurst exponents
    ! -------------------------------------------------------------
    if (rank == 0) then
        write(*,*) ""
        write(*,*) "--> TEST 3: von Karman PSD positivity, scaling, and hurst_nu sensitivity..."
        corrL = 1.0d0
        test_rdf%corrMod = cm_KARMAN
        test_rdf%method = SHINOZUKA
        test_rdf%sphere_D = 1.0d0
        test_rdf%sphere_eta = 0.2d0
        test_rdf%use_verlet_weis = .true.

        do d = 1, 3
            test_rdf%nDim = d
            allocate(test_rdf%kMax(d), test_rdf%kDelta(d), test_rdf%kNStep(d), test_rdf%xRange(d))
            test_rdf%xRange(:) = 10.0d0
            test_msh%xNTotal = 16**d

            ! Test with nu = 0.3, 0.5, 0.8
            do i = 1, 3
                if (i == 1) test_rdf%hurst_nu = 0.3d0
                if (i == 2) test_rdf%hurst_nu = 0.5d0
                if (i == 3) test_rdf%hurst_nu = 0.8d0

                call set_kPoints(test_rdf, [ (0.5d0, j=1, d) ])
                call set_SkVec(test_rdf)

                if (any(test_rdf%SkVec < 0.0d0) .or. any(ieee_is_nan(test_rdf%SkVec))) then
                    write(*,*) "FAILED: von Karman PSD negative or NaN for dim=", d, " nu=", test_rdf%hurst_nu
                    all_tests_passed = .false.
                else
                    write(*,'(A,I1,A,F5.2,A,I8,A,ES12.4,A,ES12.4)') &
                        "  [OK] von Karman dim=", d, " nu=", test_rdf%hurst_nu, &
                        " points=", test_rdf%kNTotal, " min(Sk)=", minval(test_rdf%SkVec), &
                        " max(Sk)=", maxval(test_rdf%SkVec)
                end if
                if (allocated(test_rdf%kPoints)) deallocate(test_rdf%kPoints)
                if (allocated(test_rdf%SkVec)) deallocate(test_rdf%SkVec)
            end do
            deallocate(test_rdf%kMax, test_rdf%kDelta, test_rdf%kNStep, test_rdf%xRange)
        end do
    end if

    ! -------------------------------------------------------------
    ! TEST 4: Spectral setup and PSD for all 8 models in 1D, 2D, 3D
    ! -------------------------------------------------------------
    if (rank == 0) then
        write(*,*) ""
        write(*,*) "--> TEST 4: Testing set_kPoints and set_SkVec for all 8 models in 1D, 2D, 3D..."
    end if

    do mod_idx = 1, 8
        do d = 1, 3
            test_rdf%nDim = d
            test_rdf%corrMod = models(mod_idx)
            test_rdf%method = SHINOZUKA
            test_rdf%hurst_nu = 0.5d0
            test_rdf%sphere_D = 1.0d0
            test_rdf%sphere_eta = 0.25d0
            test_rdf%use_verlet_weis = .true.
            allocate(test_rdf%kMax(d), test_rdf%kDelta(d), test_rdf%kNStep(d), test_rdf%xRange(d))
            test_rdf%xRange(:) = 10.0d0

            call set_kPoints(test_rdf, [ (0.5d0, j=1, d) ])
            call set_SkVec(test_rdf)

            if (any(test_rdf%SkVec < 0.0d0) .or. any(ieee_is_nan(test_rdf%SkVec))) then
                if (rank == 0) then
                    write(*,*) "FAILED: SkVec invalid for model ", &
                        trim(model_names(mod_idx)), " dim=", d
                    write(*,*) "  minval = ", minval(test_rdf%SkVec), &
                               " maxval = ", maxval(test_rdf%SkVec), &
                               " any(nan) = ", any(ieee_is_nan(test_rdf%SkVec))
                end if
                all_tests_passed = .false.
            else
                if (rank == 0) write(*,'(A,A,A,I1,A,I8,A,ES11.3,A,ES11.3)') &
                    "  [OK] Model: ", trim(model_names(mod_idx)), " dim=", d, &
                    " N=", test_rdf%kNTotal, " Sk[0]=", test_rdf%SkVec(1), &
                    " Sk_max=", maxval(test_rdf%SkVec)
            end if

            if (allocated(test_rdf%kPoints)) deallocate(test_rdf%kPoints)
            if (allocated(test_rdf%SkVec)) deallocate(test_rdf%SkVec)
            deallocate(test_rdf%kMax, test_rdf%kDelta, test_rdf%kNStep, test_rdf%xRange)
        end do
    end do

    ! -------------------------------------------------------------
    ! TEST 4b: corrL is twice the integral of the correlation from 0 to infinity
    ! (calculated from the spectrum, not for the cosine and monodisperse models)
    ! -------------------------------------------------------------
    block
        integer, parameter :: nk = 100000
        double precision :: k(nk), dk(nk), length, nus(3)
        integer :: inu
        nus = [0.3d0, 0.5d0, 1.5d0]
        do i = 1, nk
            length = (i - 0.5d0)/nk
            k(i)  = 10d0*length/(1d0 - length)
            dk(i) = 10d0/(1d0 - length)**2/nk
        end do
        do mod_idx = 1, 8
            if(models(mod_idx) == cm_COS .or. models(mod_idx) == cm_MONODISPERSE) cycle
            do d = 1, 3
                do inu = 1, merge(3, 1, models(mod_idx) == cm_KARMAN)
                    test_rdf%nDim = d
                    test_rdf%corrMod = models(mod_idx)
                    test_rdf%hurst_nu = nus(inu)
                    allocate(test_rdf%kPoints(d, nk))
                    test_rdf%kPoints = 0d0
                    test_rdf%kPoints(1,:) = k
                    call set_SkVec(test_rdf)
                    associate(Sk => test_rdf%SkVec)
                        if(d == 1) length = acos(-1d0)*Sk(1)/sum(Sk*dk)
                        if(d == 2) length = 2d0*sum(Sk*dk)/sum(Sk*k*dk)
                        if(d == 3) length = acos(-1d0)*sum(Sk*k*dk)/sum(Sk*k**2*dk)
                    end associate
                    if(rank == 0) write(*,'(A,A,A,I1,A,F8.4)') "  Model: ", trim(model_names(mod_idx)), &
                        " dim=", d, " 2 x integral of R / corrL = ", length
                    if(.not. abs(length - 1d0) < 5d-3) then
                        if(rank == 0) write(*,*) "FAILED: wrong definition of corrL"
                        all_tests_passed = .false.
                    end if
                    deallocate(test_rdf%kPoints, test_rdf%SkVec)
                end do
            end do
        end do
        test_rdf%hurst_nu = 0.5d0
    end block

    ! -------------------------------------------------------------
    ! TEST 5: 1D, 2D, 3D Field Generation and Normalization
    ! -------------------------------------------------------------
    if (rank == 0) then
        write(*,*) ""
        write(*,*) "--> TEST 5: 1D, 2D, 3D Field Generation & Normalization..."
    end if

    ! 1D Test with Exponential model
    block
        integer :: n_pts, minP(1), maxP(1), n_seed
        n_pts = 64
        test_rdf%nDim = 1
        test_rdf%corrMod = cm_EXPONENTIAL
        test_rdf%method = SHINOZUKA
        test_rdf%Nmc = 1
        call random_seed(size = n_seed)
        allocate(test_rdf%seed(n_seed))
        test_rdf%seed = 12345
        allocate(test_rdf%calculate(1))
        test_rdf%calculate(1) = .true.
        allocate(test_rdf%kMax(1), test_rdf%kDelta(1), test_rdf%kNStep(1), test_rdf%xRange(1))
        allocate(test_rdf%corrL(1))
        test_rdf%corrL(1) = 1.0d0
        test_rdf%xRange(1) = 20.0d0

        test_msh%xNTotal = n_pts
        allocate(test_msh%xNStep(1), test_msh%xStep(1))
        test_msh%xNStep(1) = n_pts
        test_msh%xStep(1) = 20.0d0 / dble(n_pts)

        allocate(test_rdf%xPoints(1, n_pts))
        do i = 1, n_pts
            test_rdf%xPoints(1, i) = dble(i - 1) * test_msh%xStep(1)
        end do

        allocate(test_rdf%randField(n_pts, 1))
        call gen_Std_Gauss_Shinozuka(test_rdf, test_msh)

        ! Associate and normalize
        minP(1) = 1
        maxP(1) = n_pts
        write(*,*) "DEBUG BEFORE NORM: sum = ", sum(test_rdf%randField(:, 1)), &
                   " min = ", minval(test_rdf%randField(:, 1)), &
                   " max = ", maxval(test_rdf%randField(:, 1))
        call associate_randField(test_rdf, test_msh%xNStep, test_rdf%randField)
        call normalize_randField(test_rdf%randField, minP, maxP, 1, 1, MPI_COMM_WORLD, RF_1D=test_rdf%RF_1D)
        write(*,*) "DEBUG AFTER NORM: sum = ", sum(test_rdf%randField(:, 1)), &
                   " min = ", minval(test_rdf%randField(:, 1)), &
                   " max = ", maxval(test_rdf%randField(:, 1))

        mean_val = sum(test_rdf%randField(:, 1)) / dble(n_pts)
        var_val  = sum(test_rdf%randField(:, 1)**2) / dble(n_pts)

        if (rank == 0) write(*,'(A,ES11.3,A,F8.4)') "  [OK] 1D Exponential: mean = ", mean_val, " var = ", var_val
        if (abs(mean_val) > 1d-5 .or. abs(var_val - 1.0d0) > 1d-3) then
            if (rank == 0) write(*,*) "FAILED: 1D field normalization error!"
            all_tests_passed = .false.
        end if

        deallocate(test_rdf%calculate, test_rdf%kMax, test_rdf%kDelta, test_rdf%kNStep, &
                   test_rdf%xRange, test_rdf%corrL, test_msh%xNStep, test_msh%xStep, &
                   test_rdf%xPoints, test_rdf%randField)
    end block

    ! 2D Test with Monodisperse model
    block
        integer :: n_pts, minP(2), maxP(2)
        n_pts = 20
        test_rdf%nDim = 2
        test_rdf%corrMod = cm_MONODISPERSE
        test_rdf%sphere_D = 1.0d0
        test_rdf%sphere_eta = 0.30d0
        test_rdf%use_verlet_weis = .true.
        test_rdf%method = SHINOZUKA
        test_rdf%Nmc = 1
        test_rdf%seed = 54321
        allocate(test_rdf%calculate(1))
        test_rdf%calculate(1) = .true.
        allocate(test_rdf%kMax(2), test_rdf%kDelta(2), test_rdf%kNStep(2), test_rdf%xRange(2))
        allocate(test_rdf%corrL(2))
        test_rdf%corrL(:) = 1.0d0
        test_rdf%xRange(:) = 10.0d0

        test_msh%xNTotal = n_pts * n_pts
        allocate(test_msh%xNStep(2), test_msh%xStep(2))
        test_msh%xNStep(:) = n_pts
        test_msh%xStep(:) = 10.0d0 / dble(n_pts)

        allocate(test_rdf%xPoints(2, test_msh%xNTotal))
        do i = 1, test_msh%xNTotal
            test_rdf%xPoints(1, i) = dble(mod(i-1, n_pts)) * test_msh%xStep(1)
            test_rdf%xPoints(2, i) = dble((i-1) / n_pts) * test_msh%xStep(2)
        end do

        allocate(test_rdf%randField(test_msh%xNTotal, 1))
        call gen_Std_Gauss_Shinozuka(test_rdf, test_msh)

        minP = 1
        maxP = n_pts
        call associate_randField(test_rdf, test_msh%xNStep, test_rdf%randField)
        call normalize_randField(test_rdf%randField, minP, maxP, 2, 1, MPI_COMM_WORLD, RF_2D=test_rdf%RF_2D)

        mean_val = sum(test_rdf%randField(:, 1)) / dble(test_msh%xNTotal)
        var_val  = sum(test_rdf%randField(:, 1)**2) / dble(test_msh%xNTotal)

        if (rank == 0) write(*,'(A,ES11.3,A,F8.4)') "  [OK] 2D Monodisperse: mean = ", mean_val, " var = ", var_val
        if (abs(mean_val) > 1d-5 .or. abs(var_val - 1.0d0) > 1d-3) then
            if (rank == 0) write(*,*) "FAILED: 2D field normalization error!"
            all_tests_passed = .false.
        end if

        deallocate(test_rdf%calculate, test_rdf%kMax, test_rdf%kDelta, test_rdf%kNStep, &
                   test_rdf%xRange, test_rdf%corrL, test_msh%xNStep, test_msh%xStep, &
                   test_rdf%xPoints, test_rdf%randField)
    end block

    if (rank == 0) then
        write(*,*) ""
        if (all_tests_passed) then
            write(*,*) "================================================================"
            write(*,*) "  >>> ALL CORRELATION SUITE TESTS PASSED SUCCESSFULLY! <<<     "
            write(*,*) "================================================================"
        else
            write(*,*) "================================================================"
            write(*,*) "  >>> SOME TESTS FAILED! PLEASE CHECK OUTPUT ABOVE <<<         "
            write(*,*) "================================================================"
        end if
    end if

    call MPI_FINALIZE(ierr)
end program test_all_correlations
