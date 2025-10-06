#![warn(missing_docs)]

//! Group sequential design
//!
//! This crate ports the canonical Simpson grid construction and density update
//! algorithms from the original R gsDesign implementations to Rust.

mod integration;

pub use integration::{DensityGrid, IntegrationError, IntegrationGrid, gridpts, h1, hupdate};
