# Independent reference for the unclipped Rust limits. The angle is
# measured from the positive diagonal, with adaptive integration and
# a scalar root finder from base R.
limits <- function(n, s) {
    residual <- sqrt(n - 1) * s
    cdf <- function(shift) {
        x <- -sqrt(n) * shift
        tilt <- sqrt(n * (residual^2 + x^2)) / 2
        angle <- atan2(residual, x)
        mode <- acos(-2 * tilt / (n - 2 + sqrt((n - 2)^2 + 4 * tilt^2)))
        density <- function(beta) {
            exp((n - 2) * log(sin(beta) / sin(mode)) - tilt * (cos(beta) - cos(mode)))
        }
        area <- function(a, b) {
            integrate(density, a, b, rel.tol = 1e-13, abs.tol = 1e-14,
                      subdivisions = 500)$value
        }
        left <- area(0, angle)
        left / (left + area(angle, pi))
    }
    sapply(c(.025, .975), function(q) {
        uniroot(function(d) cdf(d) - q, interval = c(-10 * s, 20 * s + 20 * s^2),
                tol = 1e-14)$root
    })
}

for (n in c(3, 4, 5, 8, 16, 50, 100)) {
    for (s in c(.0001, .1, .25, .5, 1, 2, 5)) {
        x <- limits(n, s)
        cat(sprintf("%d %.8g %.16g %.16g\n", n, s, x[1], x[2]))
    }
}
