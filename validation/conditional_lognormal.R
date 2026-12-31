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

# Independently evaluate the product approximation from binomial cumulants.
# Keep the original four columns unless explicitly testing the new rule.
if ("--product" %in% commandArgs(trailingOnly = TRUE)) {
    for (n in c(3, 8, 16, 100)) {
        for (s in c(.0001, .25, 1, 2)) {
            for (cuts in c(1, 7)) {
                m <- -6
                l <- cuts + 1
                q <- exp(m/l)
                odds <- (1-q)/q
                k <- l*(odds+2*odds^2)/(l*odds)^2
                offsets <- limits(n, s)
                # The n=3 direction is a truncated exponential. Solve
                # for the small tail directly to avoid cancellation.
                if (n == 3) {
                    tail <- function(d) {
                        x <- sqrt(n)*d
                        r <- sqrt(x*x + 2*s*s)
                        gap <- if (x > 0) 2*s*s/(r+x) else r-x
                        expm1(-sqrt(n)*gap/2)/expm1(-sqrt(n)*r)
                    }
                    offsets <- sapply(c(.975, .025), function(p)
                        uniroot(function(d) tail(d)-p, c(-10*s, 20*s+20*s*s), tol=1e-14)$root)
                }
                delta <- function(x) k*(s^2/n + x^2*(2*n-1)/(n-1))/6
                increasing <- 1 - k*offsets[2]*(2*n-1)/(3*(n-1)) > 0
                ends <- m + offsets
                if (increasing) ends <- ends - delta(offsets)
                cat(sprintf("product %d %.8g %d %d %.17g %.17g\n",
                            n, s, cuts, increasing, ends[1], ends[2]))
            }
        }
    }
}
