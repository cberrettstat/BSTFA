# plot() and other package functions call deprecated helpers internally.
# Silence the lifecycle warnings those internal calls raise during testing;
# lifecycle::expect_deprecated() still checks the user-facing deprecations.
options(lifecycle_verbosity = "quiet")
