#![recursion_limit = "256"]
use extendr_api::prelude::*;

mod energy;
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
    use energy;
    use grts;
    use sample_hex;
    use sobol;
    use srs;
}
