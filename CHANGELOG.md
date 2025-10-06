# Changelog

## gsdesign-rust 0.1.0

### New features

- Ported the `gridpts`, `h1`, and `hupdate` numerical integration routines
  from the R package gsDesign to Rust with documented APIs and
  error handling (#1).
- Added fixture-driven integration tests that mirror the Python test suite
  to validate numerical parity and error handling (#1).
