program test_document
    !! Document filters on a synthetic page: dark text lines, a blue pen
    !! stroke and a red stamp on paper under uneven light, skewed by a known
    !! angle.
    use iso_fortran_env, only: int8, int64
    use fortpix
    implicit none
    integer(int8), allocatable :: page(:, :, :), lit(:, :, :), a(:, :, :), b(:, :, :), g(:, :)
    logical, allocatable :: ink(:, :)
    real, allocatable :: quad_mask(:, :)
    integer(int64) :: hist(0:255)
    real :: black, white, angle, quad(2, 4)
    logical :: found
    integer :: failures, x, y, w, h
    failures = 0
    w = 800
    h = 1000

    call make_page(page)
    ! Light falls off by 30 % towards the right and the bottom.
    allocate(lit, mold=page)
    do y = 1, h
        do x = 1, w
            lit(:, x, y) = to_byte_real(real(u8(page(:, x, y))) * &
                (1.0 - 0.3 * real(x + y) / real(w + h)))
        end do
    end do

    call pix_flatten_background(lit, 40, a)
    call check(minval(u8(a(2, 10:w - 10:7, 5:15))) >= 245, 'flattened paper is white')
    call check(u8(a(1, 403, 105)) < 60, 'flattening keeps text dark')
    call check(u8(a(3, 450, 690)) > u8(a(1, 450, 690)) + 60, 'flattening keeps the blue pen')

    call pix_document_auto_levels(lit, black, white)
    call check(white > 150.0 .and. black < 60.0, 'auto levels find paper and ink')
    call pix_document_auto_levels(a, black, white)
    call pix_document_levels(a, black, white, 0.1, b)
    call check(minval(u8(b(:, 10:w - 10:7, 5:h - 5:11))) >= 0, 'levels run')
    call check(all(u8(b(:, 30, 30)) == 255), 'paper maps to pure white')
    call check(maxval(u8(b(:, 403, 105))) <= 25, 'text maps to black')
    call check(u8(b(3, 450, 690)) > 120 .and. u8(b(1, 450, 690)) < 60, 'blue keeps its hue')
    call check(u8(b(1, 200, 800)) > 150 .and. u8(b(2, 200, 800)) < 80, 'red keeps its hue')
    a = page
    a(:, 50:60, 900:910) = to_byte(225)
    call pix_document_levels(a, 30.0, 245.0, 0.15, b)
    call check(all(u8(b(:, 55, 905)) >= 250), 'knee hides show-through')

    call pix_rotate(page, 2.0, .false., [255, 255, 255], a)
    angle = pix_estimate_skew(a, 10.0)
    call check(abs(angle - 2.0) < 0.1, 'skew of a clockwise rotation')
    call pix_rotate(page, -3.5, .false., [255, 255, 255], a)
    angle = pix_estimate_skew(a, 10.0)
    call check(abs(angle + 3.5) < 0.1, 'skew of an anticlockwise rotation')
    call pix_deskew(a, angle, [255, 255, 255], b)
    call check(all(shape(b) == shape(a)), 'deskew keeps the size')
    call check(abs(pix_estimate_skew(b, 10.0)) < 0.1, 'deskewed page is level')

    call pix_fit_paper(page, 100.0, 200.0, 1700, 2100, .true., [255, 255, 255], a)
    call check(size(a, 2) == 1700 .and. size(a, 3) == 2100, 'paper fit has the exact size')
    call check(all(u8(a(:, 20, 20)) == 255), 'paper fit pads with white')
    call pix_fit_paper(page, 100.0, 100.0, 700, 900, .false., [255, 255, 255], a)
    call check(all(a == page(:, 1:700, 1:900)), 'top-left fit crops without resampling')

    call pix_gray(page, g)
    hist = 0
    do y = 1, h
        do x = 1, w
            hist(u8(g(x, y))) = hist(u8(g(x, y))) + 1
        end do
    end do
    x = pix_otsu_threshold(hist)
    call check(x > 40 .and. x < 240, 'Otsu separates ink from paper')
    call pix_gray(lit, g)
    call pix_sauvola(g, 51, 0.3, ink)
    call check(ink(403, 105) .and. .not. ink(30, 30) .and. .not. ink(w - 30, h - 30), &
        'Sauvola under uneven light')

    ! A page on a dark table, photographed obliquely.
    deallocate(a)
    allocate(a(3, 600, 600))
    a = to_byte(30)
    call pix_mask_polygon(600, 600, [100.0, 480.0, 520.0, 80.0], [60.0, 90.0, 560.0, 520.0], &
        quad_mask)
    where (spread(quad_mask, 1, 3) > 0.5) a = to_byte(240)
    call pix_find_page(a, quad, found)
    call check(found, 'page outline found')
    call check(maxval(abs(quad(1, :) - [100.0, 480.0, 520.0, 80.0])) < 6.0 .and. &
        maxval(abs(quad(2, :) - [60.0, 90.0, 560.0, 520.0])) < 6.0, 'page corners')
    call pix_warp_quad(a, quad, 300, 400, b)
    call check(minval(u8(b(:, 5:295, 5:395))) >= 200, 'rectified page is all paper')
    call pix_find_page(page, quad, found)
    call check(.not. found, 'a full-frame scan has no outline')

    if (failures > 0) error stop 'document tests failed'
    print '(a)', 'document: all checks passed'
contains
    subroutine make_page(p)
        integer(int8), allocatable, intent(out) :: p(:, :, :)
        integer :: line, k
        real :: t
        allocate(p(3, w, h))
        p = to_byte(240)
        ! Text lines of glyph-like blocks with gaps.
        do line = 0, 19
            do k = 0, 59
                if (mod(k * 7 + line * 3, 5) == 0) cycle
                p(:, 60 + 11 * k:66 + 11 * k, 100 + 25 * line:110 + 25 * line) = to_byte(20)
            end do
        end do
        ! Blue pen stroke and red stamp disc.
        do k = 0, 400
            t = real(k) / 400.0
            x = nint(450 + 300 * t)
            y = nint(690 + 30 * sin(6.0 * t))
            p(1, x - 3:x + 3, y - 3:y + 3) = to_byte(25)
            p(2, x - 3:x + 3, y - 3:y + 3) = to_byte(40)
            p(3, x - 3:x + 3, y - 3:y + 3) = to_byte(150)
        end do
        do y = 760, 840
            do x = 160, 240
                if ((x - 200)**2 + (y - 800)**2 < 1600) &
                    p(:, x, y) = to_byte([200, 35, 45])
            end do
        end do
        p(:, 50:60, 900:910) = to_byte(240)
    end subroutine make_page

    subroutine check(ok, what)
        logical, intent(in) :: ok
        character(*), intent(in) :: what
        if (.not. ok) then
            print '(2a)', 'FAIL: ', what
            failures = failures + 1
        end if
    end subroutine check
end program test_document
