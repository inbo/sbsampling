#![recursion_limit = "256"]
use extendr_api::prelude::*;

mod grts;
mod rng;
mod sample_hex;
mod sobol;
mod srs;

// ---------------------------------------------------------------------------
// extendr module registration
// ---------------------------------------------------------------------------

extendr_module! {
    mod sbsampling;
    use grts;
    use sample_hex;
    use sobol;
    use srs;
}
