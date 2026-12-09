module fortpix_document
    !! Filters for scanned and photographed documents: uneven illumination,
    !! chroma-preserving black and white points, skew, page outline, exact
    !! paper fit, grey and 1-bit conversion.
    use iso_fortran_env, only: int8, int64, real64
    use fortpix_base, only: u8, to_byte, to_byte_real, luma
    use fortpix_geometry, only: pix_rotate, pix_crop, pix_resize
    implicit none
    private
    public :: pix_flatten_background, pix_document_levels, pix_document_auto_levels, &
        pix_estimate_skew, pix_deskew, pix_fit_paper, pix_gray, pix_otsu_threshold, &
        pix_sauvola, pix_find_page

    real, parameter :: PI = 3.14159265358979

contains

    subroutine pix_flatten_background(src, cell, dst)
        !! Divides out a smooth paper background so that paper becomes white
        !! everywhere: scanner edge shadows, uneven lighting and paper tone.
        !! The background is a high percentile of luminance on a grid of
        !! `cell`-pixel squares; squares much darker than the page (pictures,
        !! filled areas) are filled from their neighbours so that they keep
        !! their tone. The same gain multiplies R, G and B, which keeps hue.
        integer(int8), intent(in) :: src(:, :, :)
        integer, intent(in) :: cell
        integer(int8), allocatable, intent(out) :: dst(:, :, :)
        real, allocatable :: bg(:, :), tmp(:, :)
        logical, allocatable :: valid(:, :)
        integer :: w, h, nx, ny, cx, cy, x, y, x0, y0, x1, y1, k, pass, hist(0:255), cnt
        real :: paper, fx, fy, b, gain, acc
        integer :: ix, iy, jx, jy

        w = size(src, 2)
        h = size(src, 3)
        nx = max(1, (w + cell - 1) / cell)
        ny = max(1, (h + cell - 1) / cell)
        allocate(bg(nx, ny), valid(nx, ny))
        !$omp parallel do private(cx, x0, x1, y0, y1, hist, x, y, k, cnt) collapse(2)
        do cy = 1, ny
            do cx = 1, nx
                x0 = (cx - 1) * cell + 1
                x1 = min(w, cx * cell)
                y0 = (cy - 1) * cell + 1
                y1 = min(h, cy * cell)
                hist = 0
                do y = y0, y1
                    do x = x0, x1
                        k = lum(src(:, x, y))
                        hist(k) = hist(k) + 1
                    end do
                end do
                bg(cx, cy) = real(percentile(hist, 0.9))
            end do
        end do
        !$omp end parallel do

        ! Paper level of the page: the median of the square backgrounds.
        hist = 0
        do cy = 1, ny
            do cx = 1, nx
                k = nint(bg(cx, cy))
                hist(k) = hist(k) + 1
            end do
        end do
        paper = real(percentile(hist, 0.5))
        valid = bg >= 0.6 * paper .and. bg > 16.0
        if (.not. any(valid)) then
            dst = src
            return
        end if
        ! Fill invalid squares by repeated averaging of valid neighbours.
        do pass = 1, nx + ny
            if (all(valid)) exit
            tmp = bg
            do cy = 1, ny
                do cx = 1, nx
                    if (valid(cx, cy)) cycle
                    acc = 0.0
                    cnt = 0
                    do jy = max(1, cy - 1), min(ny, cy + 1)
                        do jx = max(1, cx - 1), min(nx, cx + 1)
                            if (valid(jx, jy)) then
                                acc = acc + bg(jx, jy)
                                cnt = cnt + 1
                            end if
                        end do
                    end do
                    if (cnt > 0) tmp(cx, cy) = -acc / cnt
                end do
            end do
            where (tmp < 0.0)
                bg = -tmp
                valid = .true.
            end where
        end do
        ! Smooth twice with a 3 x 3 box.
        do pass = 1, 2
            tmp = bg
            do cy = 1, ny
                do cx = 1, nx
                    bg(cx, cy) = sum(tmp(max(1, cx - 1):min(nx, cx + 1), &
                        max(1, cy - 1):min(ny, cy + 1))) / &
                        real(size(tmp(max(1, cx - 1):min(nx, cx + 1), &
                        max(1, cy - 1):min(ny, cy + 1))))
                end do
            end do
        end do

        allocate(dst(3, w, h))
        !$omp parallel do private(x, fx, fy, ix, iy, jx, jy, b, gain, k)
        do y = 1, h
            fy = (real(y) - 0.5) / real(cell) + 0.5
            iy = max(1, min(ny, floor(fy)))
            jy = min(ny, iy + 1)
            fy = max(0.0, min(1.0, fy - real(iy)))
            do x = 1, w
                fx = (real(x) - 0.5) / real(cell) + 0.5
                ix = max(1, min(nx, floor(fx)))
                jx = min(nx, ix + 1)
                fx = max(0.0, min(1.0, fx - real(ix)))
                b = (1.0 - fy) * ((1.0 - fx) * bg(ix, iy) + fx * bg(jx, iy)) + &
                    fy * ((1.0 - fx) * bg(ix, jy) + fx * bg(jx, jy))
                gain = min(4.0, 255.0 / max(1.0, b))
                do k = 1, 3
                    dst(k, x, y) = to_byte_real(gain * real(u8(src(k, x, y))))
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine pix_flatten_background

    subroutine pix_document_levels(src, black, white, knee, dst)
        !! Maps luminance `black` to 0 and `white` to 255 and keeps each
        !! pixel's colour offsets from its luminance, so printed text turns
        !! black and paper white while blue ink and red stamps keep hue and
        !! saturation. Weak tints (below 12 levels) fade out, which also
        !! whitens yellowish paper. A `knee` (0..0.5) moves the white point
        !! down by that fraction of the range with a smooth transition, which
        !! hides show-through from the back side without clipping ink.
        integer(int8), intent(in) :: src(:, :, :)
        real, intent(in) :: black, white, knee
        integer(int8), allocatable, intent(out) :: dst(:, :, :)
        real :: lut(0:255), t, u, c(3), y, chroma, s
        integer :: v, x, yy, k
        do v = 0, 255
            t = max(0.0, min(1.0, (real(v) - black) / max(1.0, white - black)))
            ! Distance u from white shrinks by `knee` with a smooth start:
            ! u^2 / (4 knee) below 2 knee, u - knee above, rescaled to 0..1.
            u = 1.0 - t
            if (knee > 0.0) then
                if (u < 2.0 * knee) then
                    u = u * u / (4.0 * knee)
                else
                    u = u - knee
                end if
                u = u / (1.0 - knee)
            end if
            lut(v) = 255.0 * (1.0 - u)
        end do
        allocate(dst(3, size(src, 2), size(src, 3)))
        !$omp parallel do private(x, c, y, chroma, s, k, t)
        do yy = 1, size(src, 3)
            do x = 1, size(src, 2)
                c = real(u8(src(1:3, x, yy)))
                y = luma(c(1), c(2), c(3))
                c = c - y
                chroma = maxval(abs(c))
                s = max(0.0, min(1.0, (chroma - 12.0) / 12.0))
                t = interp(lut, y)
                do k = 1, 3
                    dst(k, x, yy) = to_byte_real(t + s * c(k))
                end do
            end do
        end do
        !$omp end parallel do
    end subroutine pix_document_levels

    subroutine pix_document_auto_levels(src, black, white)
        !! Black and white points for pix_document_levels: white at the lower
        !! half-maximum of the paper peak, black at the 60th percentile of
        !! neutral ink (pixels darker than half the paper level).
        integer(int8), intent(in) :: src(:, :, :)
        real, intent(out) :: black, white
        integer(int64) :: all_hist(0:255), ink(0:255)
        real :: smooth(0:255), c(3), y
        integer :: x, yy, k, peak, v
        integer(int64) :: total, acc
        all_hist = 0
        ink = 0
        !$omp parallel do private(x, c, y, k) reduction(+:all_hist, ink)
        do yy = 1, size(src, 3)
            do x = 1, size(src, 2)
                c = real(u8(src(1:3, x, yy)))
                y = luma(c(1), c(2), c(3))
                k = max(0, min(255, int(y + 0.5)))
                all_hist(k) = all_hist(k) + 1
                if (maxval(abs(c - y)) < 24.0) ink(k) = ink(k) + 1
            end do
        end do
        !$omp end parallel do
        do v = 0, 255
            smooth(v) = real(sum(all_hist(max(0, v - 2):min(255, v + 2))))
        end do
        peak = 128 + maxloc(smooth(128:255), 1) - 1
        white = real(peak)
        do v = peak, 128, -1
            if (smooth(v) < 0.5 * smooth(peak)) exit
            white = real(v)
        end do
        white = max(white, 160.0)
        total = sum(ink(0:int(0.5 * white)))
        black = 0.0
        if (total > 0) then
            acc = 0
            do v = 0, int(0.5 * white)
                acc = acc + ink(v)
                if (real(acc) >= 0.6 * real(total)) exit
            end do
            black = real(min(v, int(0.45 * white)))
        end if
    end subroutine pix_document_auto_levels

    real function pix_estimate_skew(src, max_degrees) result(angle)
        !! Clockwise angle in degrees of text lines (y grows downwards), from
        !! the sharpest horizontal projection profile of the top edges of
        !! dark strokes; searched in [-max_degrees, max_degrees] in three
        !! refinements down to 0.002 degrees.
        integer(int8), intent(in) :: src(:, :, :)
        real, intent(in) :: max_degrees
        real, allocatable :: px(:), py(:)
        integer :: w, h, x, y, n, stride, threshold
        integer(int64) :: h64(0:255)
        logical :: dark_here, dark_above
        real :: lo, hi, step
        integer :: pass

        w = size(src, 2)
        h = size(src, 3)
        h64 = 0
        !$omp parallel do private(x) reduction(+:h64)
        do y = 1, h
            do x = 1, w
                h64(lum(src(:, x, y))) = h64(lum(src(:, x, y))) + 1
            end do
        end do
        !$omp end parallel do
        threshold = pix_otsu_threshold(h64)
        n = 0
        do y = 2, h
            do x = 1, w
                dark_here = lum(src(:, x, y)) <= threshold
                if (.not. dark_here) cycle
                dark_above = lum(src(:, x, y - 1)) <= threshold
                if (.not. dark_above) n = n + 1
            end do
        end do
        angle = 0.0
        if (n < 20) return
        stride = max(1, n / 200000)
        allocate(px(n / stride + 1), py(n / stride + 1))
        n = 0
        stride_loop: block
            integer :: seen
            seen = 0
            do y = 2, h
                do x = 1, w
                    if (lum(src(:, x, y)) > threshold) cycle
                    if (lum(src(:, x, y - 1)) <= threshold) cycle
                    seen = seen + 1
                    if (mod(seen, stride) /= 0) cycle
                    if (n >= size(px)) exit stride_loop
                    n = n + 1
                    px(n) = real(x) - 0.5 * real(w)
                    py(n) = real(y)
                end do
            end do
        end block stride_loop
        lo = -max_degrees
        hi = max_degrees
        step = 0.25
        do pass = 1, 3
            angle = best_angle(px(1:n), py(1:n), h, w, lo, hi, step)
            lo = angle - 1.5 * step
            hi = angle + 1.5 * step
            step = step / 12.0
        end do
    end function pix_estimate_skew

    real function best_angle(px, py, h, w, lo, hi, step) result(best)
        real, intent(in) :: px(:), py(:), lo, hi, step
        integer, intent(in) :: h, w
        integer :: na, a, i, r, off, nb
        real :: t, score, best_score
        integer, allocatable :: bins(:)
        real, allocatable :: scores(:)
        na = nint((hi - lo) / step) + 1
        off = w + 2
        nb = h + 2 * off
        allocate(scores(na))
        !$omp parallel do private(t, bins, i, r)
        do a = 1, na
            t = tan((lo + (a - 1) * step) * PI / 180.0)
            allocate(bins(nb))
            bins = 0
            do i = 1, size(px)
                r = nint(py(i) - px(i) * t) + off
                r = max(1, min(nb, r))
                bins(r) = bins(r) + 1
            end do
            scores(a) = real(sum(real(bins, real64)**2))
            deallocate(bins)
        end do
        !$omp end parallel do
        best_score = -1.0
        best = 0.0
        do a = 1, na
            score = scores(a)
            if (score > best_score) then
                best_score = score
                best = lo + (a - 1) * step
            end if
        end do
    end function best_angle

    subroutine pix_deskew(src, degrees, fill, dst)
        !! Rotates by -degrees (undoing a clockwise skew of `degrees`) and
        !! keeps the original size; uncovered corners get `fill`.
        integer(int8), intent(in) :: src(:, :, :)
        real, intent(in) :: degrees
        integer, intent(in) :: fill(3)
        integer(int8), allocatable, intent(out) :: dst(:, :, :)
        integer(int8), allocatable :: big(:, :, :)
        integer :: w, h
        if (abs(degrees) < 1e-4) then
            dst = src
            return
        end if
        w = size(src, 2)
        h = size(src, 3)
        call pix_rotate(src, -degrees, .false., fill, big)
        call pix_crop(big, (size(big, 2) - w) / 2 + 1, (size(big, 3) - h) / 2 + 1, w, h, dst)
    end subroutine pix_deskew

    subroutine pix_fit_paper(src, src_dpi, dpi, width, height, centre, fill, dst)
        !! Resamples from `src_dpi` to `dpi` and crops or pads to exactly
        !! width x height pixels, so that the physical size is kept. With
        !! `centre` the image is centred, otherwise its top-left corner stays
        !! at the paper's (the origin of a flatbed scan).
        integer(int8), intent(in) :: src(:, :, :)
        real, intent(in) :: src_dpi, dpi
        integer, intent(in) :: width, height, fill(3)
        logical, intent(in) :: centre
        integer(int8), allocatable, intent(out) :: dst(:, :, :)
        integer(int8), allocatable :: scaled(:, :, :)
        integer :: sw, sh, ox, oy, x, y, k
        if (abs(src_dpi - dpi) > 1e-3) then
            sw = max(1, nint(size(src, 2) * dpi / src_dpi))
            sh = max(1, nint(size(src, 3) * dpi / src_dpi))
            call pix_resize(src, sw, sh, scaled)
        else
            scaled = src
        end if
        sw = size(scaled, 2)
        sh = size(scaled, 3)
        allocate(dst(3, width, height))
        do k = 1, 3
            dst(k, :, :) = to_byte(fill(k))
        end do
        ox = 0
        oy = 0
        if (centre) then
            ox = (width - sw) / 2
            oy = (height - sh) / 2
        end if
        !$omp parallel do private(x)
        do y = max(1, 1 + oy), min(height, sh + oy)
            do x = max(1, 1 + ox), min(width, sw + ox)
                dst(:, x, y) = scaled(:, x - ox, y - oy)
            end do
        end do
        !$omp end parallel do
    end subroutine pix_fit_paper

    subroutine pix_gray(src, dst)
        !! Luminance bytes (width, height).
        integer(int8), intent(in) :: src(:, :, :)
        integer(int8), allocatable, intent(out) :: dst(:, :)
        integer :: x, y
        allocate(dst(size(src, 2), size(src, 3)))
        !$omp parallel do private(x)
        do y = 1, size(src, 3)
            do x = 1, size(src, 2)
                dst(x, y) = to_byte(lum(src(:, x, y)))
            end do
        end do
        !$omp end parallel do
    end subroutine pix_gray

    pure integer function pix_otsu_threshold(hist) result(t)
        !! Otsu's threshold of a 256-bin histogram: values <= t are dark.
        integer(int64), intent(in) :: hist(0:255)
        real(real64) :: total, sum_all, w0, sum0, m0, m1, between, best
        integer :: v
        total = real(sum(hist), real64)
        sum_all = 0
        do v = 0, 255
            sum_all = sum_all + v * real(hist(v), real64)
        end do
        w0 = 0
        sum0 = 0
        best = -1
        t = 127
        do v = 0, 254
            w0 = w0 + real(hist(v), real64)
            sum0 = sum0 + v * real(hist(v), real64)
            if (w0 <= 0 .or. w0 >= total) cycle
            m0 = sum0 / w0
            m1 = (sum_all - sum0) / (total - w0)
            between = w0 * (total - w0) * (m0 - m1)**2
            if (between > best) then
                best = between
                t = v
            end if
        end do
    end function pix_otsu_threshold

    subroutine pix_sauvola(gray, window, k, ink)
        !! Sauvola's adaptive binarisation: a pixel is ink when it is darker
        !! than m (1 + k (s / 128 - 1)) with mean m and deviation s over a
        !! window x window neighbourhood (k = 0.2 to 0.5 is usual).
        integer(int8), intent(in) :: gray(:, :)
        integer, intent(in) :: window
        real, intent(in) :: k
        logical, allocatable, intent(out) :: ink(:, :)
        real(real64), allocatable :: s1(:, :), s2(:, :)
        integer :: w, h, x, y, r, x0, x1, y0, y1
        real(real64) :: n, a, b, m, var, v
        w = size(gray, 1)
        h = size(gray, 2)
        r = max(1, window / 2)
        allocate(s1(0:w, 0:h), s2(0:w, 0:h), ink(w, h))
        s1 = 0
        s2 = 0
        do y = 1, h
            a = 0
            b = 0
            do x = 1, w
                v = real(u8(gray(x, y)), real64)
                a = a + v
                b = b + v * v
                s1(x, y) = s1(x, y - 1) + a
                s2(x, y) = s2(x, y - 1) + b
            end do
        end do
        !$omp parallel do private(x, x0, x1, y0, y1, n, a, b, m, var)
        do y = 1, h
            y0 = max(1, y - r) - 1
            y1 = min(h, y + r)
            do x = 1, w
                x0 = max(1, x - r) - 1
                x1 = min(w, x + r)
                n = real((x1 - x0) * (y1 - y0), real64)
                a = s1(x1, y1) - s1(x0, y1) - s1(x1, y0) + s1(x0, y0)
                b = s2(x1, y1) - s2(x0, y1) - s2(x1, y0) + s2(x0, y0)
                m = a / n
                var = max(0.0_real64, b / n - m * m)
                ink(x, y) = real(u8(gray(x, y)), real64) <= m * (1 + k * (sqrt(var) / 128 - 1))
            end do
        end do
        !$omp end parallel do
    end subroutine pix_sauvola

    subroutine pix_find_page(src, quad, found)
        !! Corners of a bright page on a darker background (a camera or an
        !! open-lid scan): top-left, top-right, bottom-right, bottom-left as
        !! quad(:, 1:4) in pixel coordinates. `found` is false when the page
        !! covers less than 20 % of the image or touches all its borders.
        integer(int8), intent(in) :: src(:, :, :)
        real, intent(out) :: quad(2, 4)
        logical, intent(out) :: found
        integer(int8), allocatable :: small(:, :, :)
        integer, allocatable :: label(:, :), stack(:, :)
        integer(int64) :: hist(0:255)
        logical, allocatable :: bright(:, :)
        integer :: w, h, sw, sh, x, y, t, nlab, best, best_size, cnt, top, i, j, cx, cy
        real :: scale, s, smax(4)
        integer :: d
        integer, parameter :: DX(4) = [1, -1, 0, 0], DY(4) = [0, 0, 1, -1]

        found = .false.
        quad = 0.0
        w = size(src, 2)
        h = size(src, 3)
        scale = min(1.0, 512.0 / real(max(w, h)))
        sw = max(2, nint(w * scale))
        sh = max(2, nint(h * scale))
        call pix_resize(src, sw, sh, small)
        hist = 0
        do y = 1, sh
            do x = 1, sw
                hist(lum(small(:, x, y))) = hist(lum(small(:, x, y))) + 1
            end do
        end do
        t = pix_otsu_threshold(hist)
        allocate(bright(sw, sh), label(sw, sh), stack(2, sw * sh))
        do y = 1, sh
            do x = 1, sw
                bright(x, y) = lum(small(:, x, y)) > t
            end do
        end do
        label = 0
        nlab = 0
        best = 0
        best_size = 0
        do y = 1, sh
            do x = 1, sw
                if (.not. bright(x, y) .or. label(x, y) /= 0) cycle
                nlab = nlab + 1
                cnt = 0
                top = 1
                stack(:, 1) = [x, y]
                label(x, y) = nlab
                do while (top > 0)
                    i = stack(1, top)
                    j = stack(2, top)
                    top = top - 1
                    cnt = cnt + 1
                    do d = 1, 4
                        cx = i + DX(d)
                        cy = j + DY(d)
                        if (cx < 1 .or. cy < 1 .or. cx > sw .or. cy > sh) cycle
                        if (.not. bright(cx, cy)) cycle
                        if (label(cx, cy) /= 0) cycle
                        label(cx, cy) = nlab
                        top = top + 1
                        stack(:, top) = [cx, cy]
                    end do
                end do
                if (cnt > best_size) then
                    best_size = cnt
                    best = nlab
                end if
            end do
        end do
        if (best == 0) return
        if (real(best_size) < 0.2 * sw * sh) return
        ! Paper touching every border fills the frame: nothing to rectify.
        if (any(label(1, :) == best) .and. any(label(sw, :) == best) .and. &
            any(label(:, 1) == best) .and. any(label(:, sh) == best)) return
        smax = -huge(1.0)
        do y = 1, sh
            do x = 1, sw
                if (label(x, y) /= best) cycle
                ! Extremes of -x-y, x-y, x+y, y-x give the four corners.
                s = -real(x + y)
                if (s > smax(1)) then
                    smax(1) = s
                    quad(:, 1) = [real(x) - 1.0, real(y) - 1.0]
                end if
                s = real(x - y)
                if (s > smax(2)) then
                    smax(2) = s
                    quad(:, 2) = [real(x), real(y) - 1.0]
                end if
                s = real(x + y)
                if (s > smax(3)) then
                    smax(3) = s
                    quad(:, 3) = [real(x), real(y)]
                end if
                s = real(y - x)
                if (s > smax(4)) then
                    smax(4) = s
                    quad(:, 4) = [real(x) - 1.0, real(y)]
                end if
            end do
        end do
        quad(1, :) = quad(1, :) * real(w) / real(sw)
        quad(2, :) = quad(2, :) * real(h) / real(sh)
        found = .true.
    end subroutine pix_find_page

    pure integer function lum(rgb)
        integer(int8), intent(in) :: rgb(3)
        real :: l
        l = luma(real(u8(rgb(1))), real(u8(rgb(2))), real(u8(rgb(3))))
        lum = max(0, min(255, int(l + 0.5)))
    end function lum

    pure integer function percentile(hist, q) result(v)
        integer, intent(in) :: hist(0:255)
        real, intent(in) :: q
        integer :: acc, total
        total = sum(hist)
        acc = 0
        do v = 0, 255
            acc = acc + hist(v)
            if (real(acc) >= q * real(total)) return
        end do
        v = 255
    end function percentile

    pure real function interp(lut, y)
        real, intent(in) :: lut(0:255), y
        integer :: i
        real :: f
        i = max(0, min(254, int(y)))
        f = max(0.0, min(1.0, y - real(i)))
        interp = (1.0 - f) * lut(i) + f * lut(i + 1)
    end function interp
end module fortpix_document
