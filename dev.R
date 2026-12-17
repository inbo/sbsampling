
# Run format, clippy, and tests using the GNU toolchain
system2("cargo", args = c("fmt", "--manifest-path", "src/rust/Cargo.toml"))

# Run clippy (linter)
rextendr::cargo("clippy")

# Run Rust unit tests with the GNU toolchain

# rextendr::cargo("test")

pkgbuild::with_build_tools({
  withr::with_envvar(c("CARGO_TARGET_X86_64_PC_WINDOWS_GNU_LINKER" = "gcc"), {
    system2("cargo",
            args = c("test",
                     "--manifest-path", "src/rust/Cargo.toml",
                     "--target", "x86_64-pc-windows-gnu"))
  })
})

# ==========================================
# 1. R PACKAGE DEVELOPMENT
# ==========================================
# Clean up old build artifacts (crucial after a linker error)
rextendr::clean()

# for offline
rextendr::vendor_crates()

# Regenerate the extendr wrappers and documentation
devtools::document()

# Run R-level unit tests
devtools::test()

# ==========================================
# 2. COMPILE & LOAD
# ==========================================
# Restart the R session to ensure no old DLLs are locked in memory
rstudioapi::restartSession()

# Build and install the package locally (Triggers Cargo --release)
devtools::install()

# (Alternative) devtools::load_all() # runs Rust code in debug mode - slower

# Build the binary for Windows
src_pkg <- devtools::build(binary = FALSE, vignettes = TRUE)
devtools::build(pkg = src_pkg, binary = TRUE)
#install.packages("../sbsampling_0.1.0.zip", repos = NULL, type = "win.binary")

# Code to see file sizes in tar.gz (CRAN has a 5Mb limit)
# Replace with the actual path to your .tar.gz file
tar_path <- "../sbsampling_0.1.0.tar.gz"

# Extract to a temporary directory and measure file sizes
tmp <- tempfile()
dir.create(tmp)
untar(tar_path, exdir = tmp)

files <- list.files(tmp, recursive = TRUE, full.names = TRUE)
sizes <- data.frame(
  file = sub(
    paste0("^", normalizePath(tmp, winslash = "/"), "/"), "",
    normalizePath(files, winslash = "/")
  ),
  size_kb = round(file.info(files)$size / 1024, 1)
)

# Show the 15 largest files
head(sizes[order(-sizes$size_kb), ], 15)

# Clean up temp directory
unlink(tmp, recursive = TRUE)

