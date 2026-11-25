// src/sobol.rs — Unified Spatially Balanced Sampling (Sobol Engine)
//
// Supports two complementary execution strategies:
// 1. "acceptance sampling" (BAS): Generates candidate points across the bounding
//    box and accepts those inside the polygon. Best for compact/dense shapes.
// 2. "routing" (Continuous GRTS): Maps the 1D Morton-interleaved sequence
//    down an exact-area quadtree. Zero rejection, ideal for sparse/narrow domains.
// 3. "warp" (2-D hierarchical sample warping): Keeps the two Sobol coordinates
//    (u1, u2) separate and pushes them down the same exact-area quadtree as a
//    binary-tree Rosenblatt transform (x-split with u1, then conditional
//    y-split with u2, rescaling both after every level). On a full cell the
//    warp is the identity, so the (0,m,2)-net is recovered exactly; clipping
//    deforms the net smoothly instead of relabelling it along a Morton curve.
//    Zero rejection, prefix stable.

use crate::rng;
use extendr_api::prelude::*;
use geo::algorithm::bounding_rect::BoundingRect;
use geo::algorithm::contains::Contains;
use geo::{Coord, Geometry, LineString, Point, Polygon, Rect};
use geo_traits::to_geo::ToGeoGeometry;
use rstar::primitives::{GeomWithData, Rectangle};
use rstar::{RTree, RTreeObject, AABB};
use wkb::reader::Wkb;

const LON_MIN: f64 = -180.0;
const LON_MAX: f64 = 180.0;
const LEAF_DEPTH: u32 = 28;
const DENSIFY_DEG: f64 = 0.01;
/// Largest rank that an R double represents exactly.
const MAX_EXACT_RANK: u64 = 1 << 53; // 2^53

// ---------------------------------------------------------------------------
// Angular coordinate transforms (Equal-Area on WGS-84 ellipsoid)
// ---------------------------------------------------------------------------

// WGS-84 ellipsoid constants:
// f = 1 / 298.257223563
// e^2 = 2f - f^2 = 0.0066943799901413165
// e   = sqrt(e^2) = 0.08181919084262149
const WGS84_E2: f64 = 0.0066943799901413165;
const WGS84_E: f64 = 0.08181919084262149;
const WGS84_ONE_MINUS_E2: f64 = 1.0 - WGS84_E2;
// q_p = 1 + (1-e^2)/e * atanh(e)
//     = 1 + (1-e^2)/(2e) * ln((1+e)/(1-e))
//   = 1.9955310875028373 (verified: matches q(pi/2) to 1 ULP)
const WGS84_QP: f64 = 1.9955310875028373;

/// Evaluates Snyder's q(phi) for the WGS-84 ellipsoid:
/// q = (1 - e^2) * (sin(phi) / (1 - e^2 * sin^2(phi)) - 1/(2e) * ln((1 - e*sin(phi)) / (1 + e*sin(phi))))
#[inline]
fn wgs84_q(sin_phi: f64) -> f64 {
    let es = WGS84_E * sin_phi;
    let term1 = sin_phi / (1.0 - WGS84_E2 * sin_phi * sin_phi);
    // (1 / 2e) * ln((1 - es) / (1 + es)) = -atanh(es) / e
    let term2 = -es.atanh() / WGS84_E;
    WGS84_ONE_MINUS_E2 * (term1 - term2)
}

/// Derivative dq/dphi = 2 * (1 - e^2) * cos(phi) / (1 - e^2 * sin^2(phi))^2
#[inline]
fn wgs84_dq_dphi(sin_phi: f64, cos_phi: f64) -> f64 {
    let denom = 1.0 - WGS84_E2 * sin_phi * sin_phi;
    2.0 * WGS84_ONE_MINUS_E2 * cos_phi / (denom * denom)
}

#[inline]
fn lat_to_s(lat_deg: f64) -> f64 {
    let phi = lat_deg.to_radians();
    let sin_phi = phi.sin();
    // Authalic coordinate s = sin(beta) = q(phi) / q_p
    (wgs84_q(sin_phi) / WGS84_QP).clamp(-1.0, 1.0)
}

#[inline]
fn s_to_lat(s: f64) -> f64 {
    let s_clamped = s.clamp(-1.0, 1.0);
    let target_q = s_clamped * WGS84_QP;

    // Initial estimate using authalic latitude beta = asin(s)
    let mut phi = s_clamped.asin();

    // Newton-Raphson iteration: f(phi) = q(phi) - target_q = 0
    // Converges to machine precision in 2-3 iterations due to tiny e^2
    for _ in 0..4 {
        let (sin_phi, cos_phi) = phi.sin_cos();
        if cos_phi.abs() < 1e-12 {
            break; // Exactly or virtually at the pole
        }
        let f = wgs84_q(sin_phi) - target_q;
        let df = wgs84_dq_dphi(sin_phi, cos_phi);
        let delta = f / df;
        phi -= delta;
        if delta.abs() < 1e-12 {
            break;
        }
    }

    phi.to_degrees()
}

// ---------------------------------------------------------------------------
// Sobol Generation & Owen Scrambling
// ---------------------------------------------------------------------------

const DIRECTION_VECTORS: [[u32; 32]; 5] = [
    // dim 0: Van der Corput
    [
        0x80000000, 0x40000000, 0x20000000, 0x10000000, 0x08000000, 0x04000000, 0x02000000,
        0x01000000, 0x00800000, 0x00400000, 0x00200000, 0x00100000, 0x00080000, 0x00040000,
        0x00020000, 0x00010000, 0x00008000, 0x00004000, 0x00002000, 0x00001000, 0x00000800,
        0x00000400, 0x00000200, 0x00000100, 0x00000080, 0x00000040, 0x00000020, 0x00000010,
        0x00000008, 0x00000004, 0x00000002, 0x00000001,
    ],
    // dim 1: Joe-Kuo d=2 (s=1, a=0, m=[1])
    [
        0x80000000, 0xc0000000, 0xa0000000, 0xf0000000, 0x88000000, 0xcc000000, 0xaa000000,
        0xff000000, 0x80800000, 0xc0c00000, 0xa0a00000, 0xf0f00000, 0x88880000, 0xcccc0000,
        0xaaaa0000, 0xffff0000, 0x80008000, 0xc000c000, 0xa000a000, 0xf000f000, 0x88008800,
        0xcc00cc00, 0xaa00aa00, 0xff00ff00, 0x80808080, 0xc0c0c0c0, 0xa0a0a0a0, 0xf0f0f0f0,
        0x88888888, 0xcccccccc, 0xaaaaaaaa, 0xffffffff,
    ],
    // dim 2: Joe-Kuo d=3 (s=2, a=1, m=[1,3])
    [
        0x80000000, 0xc0000000, 0x60000000, 0x90000000, 0xe8000000, 0x5c000000, 0x8e000000,
        0xc5000000, 0x68800000, 0x9cc00000, 0xee600000, 0x55900000, 0x80680000, 0xc09c0000,
        0x60ee0000, 0x90550000, 0xe8808000, 0x5cc0c000, 0x8e606000, 0xc5909000, 0x6868e800,
        0x9c9c5c00, 0xeeee8e00, 0x5555c500, 0x8000e880, 0xc0005cc0, 0x60008e60, 0x9000c590,
        0xe8006868, 0x5c009c9c, 0x8e00eeee, 0xc5005555,
    ],
    // dim 3: Joe-Kuo d=4 (s=3, a=1, m=[1,3,1])
    [
        0x80000000, 0xc0000000, 0x20000000, 0x50000000, 0xf8000000, 0x74000000, 0xa2000000,
        0x93000000, 0xd8800000, 0x25400000, 0x59e00000, 0xe6d00000, 0x78080000, 0xb40c0000,
        0x82020000, 0xc3050000, 0x208f8000, 0x51474000, 0xfbea2000, 0x75d93000, 0xa0858800,
        0x914e5400, 0xdbe79e00, 0x25db6d00, 0x58800080, 0xe54000c0, 0x79e00020, 0xb6d00050,
        0x800800f8, 0xc00c0074, 0x200200a2, 0x50050093,
    ],
    // dim 4: Joe-Kuo d=5 (s=3, a=2, m=[1,1,1])
    [
        0x80000000, 0x40000000, 0x20000000, 0xb0000000, 0xf8000000, 0xdc000000, 0x7a000000,
        0x9d000000, 0x5a800000, 0x2fc00000, 0xa1600000, 0xf0b00000, 0xda880000, 0x6fc40000,
        0x81620000, 0x40bb0000, 0x22878000, 0xb3c9c000, 0xfb65a000, 0xddb2d000, 0x78022800,
        0x9c0b3c00, 0x5a0fb600, 0x2d0ddb00, 0xa2878080, 0xf3c9c040, 0xdb65a020, 0x6db2d0b0,
        0x800228f8, 0x400b3cdc, 0x200fb67a, 0xb00ddb9d,
    ],
];

#[inline]
fn sobol_raw(mut index: u32, dimension: usize) -> u32 {
    let v = &DIRECTION_VECTORS[dimension];
    let mut result = 0u32;
    let mut i = 0usize;
    while index > 0 {
        if index & 1 != 0 {
            result ^= v[i];
        }
        index >>= 1;
        i += 1;
    }
    result
}

#[inline]
fn lk_hash(mut x: u32, seed: u32) -> u32 {
    x ^= x.wrapping_mul(0x3d20_adea);
    x = x.wrapping_add(seed);
    x = x.wrapping_mul((seed >> 16) | 1);
    x ^= x.wrapping_mul(0x0552_6c56);
    x ^= x.wrapping_mul(0x53a2_2864);
    x
}

const N_DIMS: usize = DIRECTION_VECTORS.len();

#[inline]
fn dim_seeds(global_seed: u64) -> [u32; N_DIMS] {
    let mut rng = rng::seeded_rng(global_seed);
    std::array::from_fn(|_| rng::next_u32_hi(&mut rng))
}

#[inline]
fn owen_scramble(x: u32, seed: u32) -> u32 {
    let x = x.reverse_bits();
    let x = lk_hash(x, seed);
    x.reverse_bits()
}

#[inline]
fn expand_bits_32(v: u32) -> u64 {
    let mut x = v as u64;
    x = (x | (x << 16)) & 0x0000FFFF0000FFFF;
    x = (x | (x << 8)) & 0x00FF00FF00FF00FF;
    x = (x | (x << 4)) & 0x0F0F0F0F0F0F0F0F;
    x = (x | (x << 2)) & 0x3333333333333333;
    x = (x | (x << 1)) & 0x5555555555555555;
    x
}

#[inline]
pub(crate) fn morton_interleave(x: u32, y: u32) -> u64 {
    expand_bits_32(x) | (expand_bits_32(y) << 1)
}

// ---------------------------------------------------------------------------
// Geometry Processing & Clipping
// ---------------------------------------------------------------------------

#[derive(Clone)]
struct SignedRing {
    coords: Vec<Coord>,
    sign: f64,
}

fn densify_and_transform_ring(ring: &LineString) -> Vec<Coord> {
    let coords = ring.0.as_slice();
    if coords.len() < 2 {
        return coords
            .iter()
            .map(|c| Coord {
                x: c.x,
                y: lat_to_s(c.y),
            })
            .collect();
    }

    let mut out: Vec<Coord> = Vec::with_capacity(coords.len() * 4);

    for window in coords.windows(2) {
        let (p0, p1) = (window[0], window[1]);
        let max_span = (p1.x - p0.x).abs().max((p1.y - p0.y).abs());
        let n_segs = if max_span > DENSIFY_DEG {
            (max_span / DENSIFY_DEG).ceil() as usize
        } else {
            1
        };

        for k in 0..n_segs {
            let t = k as f64 / n_segs as f64;
            let lon = p0.x + t * (p1.x - p0.x);
            let lat = p0.y + t * (p1.y - p0.y);
            out.push(Coord {
                x: lon,
                y: lat_to_s(lat),
            });
        }
    }

    let last = coords.last().unwrap();
    out.push(Coord {
        x: last.x,
        y: lat_to_s(last.y),
    });
    out
}

fn collect_rings(geometry: &Geometry, rings: &mut Vec<SignedRing>) -> extendr_api::Result<()> {
    match geometry {
        Geometry::Polygon(p) => {
            rings.push(SignedRing {
                coords: densify_and_transform_ring(p.exterior()),
                sign: 1.0,
            });
            for hole in p.interiors() {
                rings.push(SignedRing {
                    coords: densify_and_transform_ring(hole),
                    sign: -1.0,
                });
            }
        }
        Geometry::MultiPolygon(mp) => {
            for p in &mp.0 {
                collect_rings(&Geometry::Polygon(p.clone()), rings)?;
            }
        }
        Geometry::GeometryCollection(gc) => {
            for g in gc.iter() {
                collect_rings(g, rings)?;
            }
        }
        other => {
            return Err(Error::Other(format!(
                "Unsupported geometry type: {}. Geometry must be POLYGON or \
                 MULTIPOLYGON (buffer lines or points into polygons first).",
                geometry_type_name(other)
            )))
        }
    }
    Ok(())
}

/// Human-readable name of a `geo::Geometry` variant, for error messages.
fn geometry_type_name(geom: &Geometry) -> &'static str {
    match geom {
        Geometry::Point(_) => "Point",
        Geometry::Line(_) => "Line",
        Geometry::LineString(_) => "LineString",
        Geometry::Polygon(_) => "Polygon",
        Geometry::MultiPoint(_) => "MultiPoint",
        Geometry::MultiLineString(_) => "MultiLineString",
        Geometry::MultiPolygon(_) => "MultiPolygon",
        Geometry::GeometryCollection(_) => "GeometryCollection",
        Geometry::Rect(_) => "Rect",
        Geometry::Triangle(_) => "Triangle",
    }
}

fn extract_signed_rings(geometry: &Geometry) -> extendr_api::Result<Vec<SignedRing>> {
    let mut rings = Vec::new();
    collect_rings(geometry, &mut rings)?;
    Ok(rings)
}

#[inline]
fn inside(p: &Coord, edge: u8, val: f64) -> bool {
    match edge {
        0 => p.x >= val,
        1 => p.x <= val,
        2 => p.y >= val,
        3 => p.y <= val,
        _ => unreachable!(),
    }
}

#[inline]
fn intersect(p1: &Coord, p2: &Coord, edge: u8, val: f64) -> Coord {
    match edge {
        0 | 1 => Coord {
            x: val,
            y: p1.y + (val - p1.x) / (p2.x - p1.x) * (p2.y - p1.y),
        },
        2 | 3 => Coord {
            x: p1.x + (val - p1.y) / (p2.y - p1.y) * (p2.x - p1.x),
            y: val,
        },
        _ => unreachable!(),
    }
}

fn clip_edge(input: &[Coord], edge: u8, val: f64) -> Vec<Coord> {
    let mut out = Vec::with_capacity(input.len());
    if input.is_empty() {
        return out;
    }
    let mut prev = *input.last().unwrap();
    let mut prev_in = inside(&prev, edge, val);

    for &curr in input {
        let curr_in = inside(&curr, edge, val);
        if curr_in != prev_in {
            out.push(intersect(&prev, &curr, edge, val));
        }
        if curr_in {
            out.push(curr);
        }
        prev = curr;
        prev_in = curr_in;
    }
    out
}

fn clip_sh(input: &[Coord], xmin: f64, xmax: f64, ymin: f64, ymax: f64) -> Vec<Coord> {
    let p = clip_edge(input, 0, xmin);
    let p = clip_edge(&p, 1, xmax);
    let p = clip_edge(&p, 2, ymin);
    clip_edge(&p, 3, ymax)
}

fn calculate_clipped_area(rings: &[SignedRing], xmin: f64, xmax: f64, ymin: f64, ymax: f64) -> f64 {
    let mut total_area = 0.0;
    for ring in rings {
        let clipped = clip_sh(&ring.coords, xmin, xmax, ymin, ymax);
        if clipped.len() >= 3 {
            total_area += shoelace_abs(&clipped) * ring.sign;
        }
    }
    total_area.max(0.0)
}

fn bounding_rect_geom(geometry: &Geometry) -> Option<Rect> {
    match geometry {
        Geometry::Polygon(p) => p.bounding_rect(),
        Geometry::MultiPolygon(m) => m.bounding_rect(),
        Geometry::GeometryCollection(gc) => {
            gc.iter().filter_map(bounding_rect_geom).reduce(|a, b| {
                Rect::new(
                    Coord {
                        x: a.min().x.min(b.min().x),
                        y: a.min().y.min(b.min().y),
                    },
                    Coord {
                        x: a.max().x.max(b.max().x),
                        y: a.max().y.max(b.max().y),
                    },
                )
            })
        }
        _ => None,
    }
}

#[cfg(test)]
fn geometry_contains(geometry: &Geometry, point: &Point) -> bool {
    match geometry {
        Geometry::Polygon(p) => p.contains(point),
        Geometry::MultiPolygon(mp) => mp.contains(point),
        Geometry::GeometryCollection(gc) => gc.iter().any(|g| geometry_contains(g, point)),
        _ => false,
    }
}

/// Polygons with at least this many vertices get their own edge index.
const EDGE_INDEX_MIN_VERTICES: usize = 64;

struct Edge {
    a: [f64; 2],
    b: [f64; 2],
}

impl RTreeObject for Edge {
    type Envelope = AABB<[f64; 2]>;
    fn envelope(&self) -> Self::Envelope {
        AABB::from_corners(self.a, self.b)
    }
}

enum PolyIndex {
    Small(Polygon),
    Large { xmax: f64, edges: RTree<Edge> },
}

impl PolyIndex {
    fn contains(&self, x: f64, y: f64) -> bool {
        match self {
            PolyIndex::Small(p) => p.contains(&Point::new(x, y)),
            PolyIndex::Large { xmax, edges } => {
                let ray = AABB::from_corners([x, y], [*xmax, y]);
                let mut inside = false;
                for e in edges.locate_in_envelope_intersecting(&ray) {
                    if (e.a[1] > y) != (e.b[1] > y) {
                        let xi = e.a[0] + (y - e.a[1]) * (e.b[0] - e.a[0]) / (e.b[1] - e.a[1]);
                        if x < xi {
                            inside = !inside;
                        }
                    }
                }
                inside
            }
        }
    }
}

/// Spatial index for point-in-geometry tests (any-of over all polygons).
///
/// Level 1: R-tree over polygon bounding boxes, so a candidate only touches
/// polygons whose box contains it. Level 2: for polygons with many vertices,
/// an R-tree over edges; containment is an even-odd ray cast to +x that only
/// visits edges whose box meets the ray. Holes are handled by the even-odd rule.
struct PointLocator {
    polys: Vec<PolyIndex>,
    tree: RTree<GeomWithData<Rectangle<[f64; 2]>, usize>>,
}

impl PointLocator {
    fn new(geometry: &Geometry) -> Self {
        let mut polys = Vec::new();
        let mut boxes = Vec::new();
        Self::collect(geometry, &mut polys, &mut boxes);
        Self {
            polys,
            tree: RTree::bulk_load(boxes),
        }
    }

    fn collect(
        g: &Geometry,
        polys: &mut Vec<PolyIndex>,
        boxes: &mut Vec<GeomWithData<Rectangle<[f64; 2]>, usize>>,
    ) {
        match g {
            Geometry::Polygon(p) => Self::add(p, polys, boxes),
            Geometry::MultiPolygon(mp) => mp.0.iter().for_each(|p| Self::add(p, polys, boxes)),
            Geometry::GeometryCollection(gc) => {
                gc.iter().for_each(|g| Self::collect(g, polys, boxes))
            }
            _ => {}
        }
    }

    fn add(
        p: &Polygon,
        polys: &mut Vec<PolyIndex>,
        boxes: &mut Vec<GeomWithData<Rectangle<[f64; 2]>, usize>>,
    ) {
        let Some(r) = p.bounding_rect() else { return };
        let n_vertices: usize = std::iter::once(p.exterior())
            .chain(p.interiors())
            .map(|ring| ring.0.len())
            .sum();
        let idx = if n_vertices >= EDGE_INDEX_MIN_VERTICES {
            let edges: Vec<Edge> = std::iter::once(p.exterior())
                .chain(p.interiors())
                .flat_map(|ring| ring.0.windows(2))
                .map(|w| Edge {
                    a: [w[0].x, w[0].y],
                    b: [w[1].x, w[1].y],
                })
                .collect();
            PolyIndex::Large {
                xmax: r.max().x,
                edges: RTree::bulk_load(edges),
            }
        } else {
            PolyIndex::Small(p.clone())
        };
        boxes.push(GeomWithData::new(
            Rectangle::from_corners([r.min().x, r.min().y], [r.max().x, r.max().y]),
            polys.len(),
        ));
        polys.push(idx);
    }

    #[inline]
    fn contains(&self, x: f64, y: f64) -> bool {
        self.tree
            .locate_all_at_point(&[x, y])
            .any(|e| self.polys[e.data].contains(x, y))
    }
}

// ---------------------------------------------------------------------------
// Routing Engine
// ---------------------------------------------------------------------------

#[derive(Clone, Copy)]
struct CellBounds {
    xmin: f64,
    xmax: f64,
    ymin: f64,
    ymax: f64,
}

#[derive(Debug, Clone)]
struct TargetPoint {
    id: usize,
    /// Area offset (equal-area plane) from the start of the *current* cell.
    offset: f64,
    lon: f64,
    lat: f64, // sin(lat) space until the final transform
}

/// Shoelace area with coordinates shifted to the first vertex, so tiny cells
/// far from the origin don't lose all precision to cancellation.
fn shoelace_abs(coords: &[Coord]) -> f64 {
    if coords.len() < 3 {
        return 0.0;
    }
    let o = coords[0];
    let mut area = 0.0;
    for i in 0..coords.len() {
        let (p, q) = (coords[i], coords[(i + 1) % coords.len()]);
        area += (p.x - o.x) * (q.y - o.y) - (q.x - o.x) * (p.y - o.y);
    }
    (area / 2.0).abs()
}

/// Area-weighted centroid of the (signed) clipped rings, origin-shifted for
/// the same precision reason. Returns None if the net area is not positive.
fn clipped_centroid(rings: &[SignedRing]) -> Option<Coord> {
    let (mut a_sum, mut cx, mut cy) = (0.0, 0.0, 0.0);
    for ring in rings {
        let c = &ring.coords;
        if c.len() < 3 {
            continue;
        }
        let o = c[0];
        let (mut a2, mut sx, mut sy) = (0.0, 0.0, 0.0);
        for i in 0..c.len() {
            let (p, q) = (c[i], c[(i + 1) % c.len()]);
            let (px, py, qx, qy) = (p.x - o.x, p.y - o.y, q.x - o.x, q.y - o.y);
            let cross = px * qy - qx * py;
            a2 += cross;
            sx += (px + qx) * cross;
            sy += (py + qy) * cross;
        }
        if a2 == 0.0 {
            continue;
        }
        let area = (a2 / 2.0).abs();
        // centroid = sum / (3 * a2); orientation-independent
        let (gx, gy) = (o.x + sx / (3.0 * a2), o.y + sy / (3.0 * a2));
        a_sum += ring.sign * area;
        cx += ring.sign * area * gx;
        cy += ring.sign * area * gy;
    }
    (a_sum > 0.0).then(|| Coord {
        x: cx / a_sum,
        y: cy / a_sum,
    })
}

/// Clip every ring to `cell`, dropping rings that vanish.
fn clip_rings(rings: &[SignedRing], cell: CellBounds) -> Vec<SignedRing> {
    rings
        .iter()
        .filter_map(|r| {
            let c = clip_sh(&r.coords, cell.xmin, cell.xmax, cell.ymin, cell.ymax);
            (c.len() >= 3).then_some(SignedRing {
                coords: c,
                sign: r.sign,
            })
        })
        .collect()
}

/// Split a cell into 4 quadrants. Index = x_high + 2 * y_high:
/// 0 = (xl, yl), 1 = (xh, yl), 2 = (xl, yh), 3 = (xh, yh).
fn split_cell(cell: CellBounds) -> [CellBounds; 4] {
    let xmid = (cell.xmin + cell.xmax) * 0.5;
    let ymid = (cell.ymin + cell.ymax) * 0.5;
    [
        CellBounds {
            xmax: xmid,
            ymax: ymid,
            ..cell
        },
        CellBounds {
            xmin: xmid,
            ymax: ymid,
            ..cell
        },
        CellBounds {
            xmax: xmid,
            ymin: ymid,
            ..cell
        },
        CellBounds {
            xmin: xmid,
            ymin: ymid,
            ..cell
        },
    ]
}

/// Output location for points that reach the leaf depth.
fn leaf_centroid(local_rings: &[SignedRing], cell: CellBounds) -> Coord {
    clipped_centroid(local_rings).unwrap_or(Coord {
        x: (cell.xmin + cell.xmax) * 0.5,
        y: (cell.ymin + cell.ymax) * 0.5,
    })
}

fn route(
    pts: &mut [TargetPoint],
    rings: &[SignedRing],
    cell: CellBounds,
    depth: u32,
) -> Result<(), String> {
    if pts.is_empty() {
        return Ok(());
    }

    let local_rings = clip_rings(rings, cell);
    if local_rings.is_empty() {
        return Err(format!(
            "{} point(s) routed into a cell with no geometry (depth {depth})",
            pts.len()
        ));
    }

    if depth == LEAF_DEPTH {
        let c = leaf_centroid(&local_rings, cell);
        for p in pts.iter_mut() {
            p.lon = c.x;
            p.lat = c.y;
        }
        return Ok(());
    }

    let quads = split_cell(cell);
    let areas = quads.map(|q| calculate_clipped_area(&local_rings, q.xmin, q.xmax, q.ymin, q.ymax));

    // Overshoot from rounding goes to the last child that has area, so a point
    // can never be sent to an empty child.
    let last = areas
        .iter()
        .rposition(|&a| a > 0.0)
        .ok_or_else(|| format!("no child cell with positive area (depth {depth})"))?;

    let mut rest: &mut [TargetPoint] = pts;
    let mut base = 0.0;
    for k in 0..=last {
        let group: &mut [TargetPoint] = if k == last {
            std::mem::take(&mut rest)
        } else {
            let thr = base + areas[k];
            let i = rest.partition_point(|p| p.offset < thr);
            let (g, t) = std::mem::take(&mut rest).split_at_mut(i);
            rest = t;
            g
        };
        for p in group.iter_mut() {
            p.offset = (p.offset - base).max(0.0);
        }
        route(group, &local_rings, quads[k], depth + 1)?;
        base += areas[k];
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// 2-D Warp Routing (hierarchical sample warping / binary Rosenblatt transform)
// ---------------------------------------------------------------------------

/// Largest f64 strictly below 1.0; keeps rescaled coordinates in [0, 1).
const U_MAX: f64 = 1.0 - f64::EPSILON / 2.0;
const INV_2_32: f64 = 1.0 / 4_294_967_296.0;

#[derive(Debug, Clone)]
struct WarpPoint {
    id: usize,
    /// Remaining x-coordinate of the Sobol pair, relative to the current cell.
    u1: f64,
    /// Remaining y-coordinate of the Sobol pair, relative to the current cell.
    u2: f64,
    /// Scratch: child quadrant chosen at the current level.
    q: u8,
    lon: f64,
    lat: f64, // sin(lat) space until the final transform
}

/// Choose between two sides with areas `a_lo`, `a_hi` using `u` in [0, 1).
/// Returns (picked_high, rescaled u). The caller guarantees `a_lo + a_hi > 0`.
/// A side with zero area is never picked: `a_lo == 0` gives p = 0 (u < 0 is
/// false) and `a_hi == 0` gives p = 1 (u < 1 is always true).
#[inline]
fn warp_pick(u: f64, a_lo: f64, a_hi: f64) -> (bool, f64) {
    let p = a_lo / (a_lo + a_hi);
    if u < p {
        (false, (u / p).min(U_MAX))
    } else {
        (true, ((u - p) / (1.0 - p)).clamp(0.0, U_MAX))
    }
}

/// Route points described by their own Sobol pair (u1, u2) down the exact-area
/// quadtree. At every cell: split in x with u1 using the marginal area
/// fractions, then split in y with u2 using the conditional area fractions
/// inside the chosen x-half, and rescale both coordinates to the chosen child.
/// For a cell fully inside the polygon all fractions are 1/2, the rescaling
/// consumes exactly one bit of each coordinate, and the Sobol net is preserved.
fn route_warp(
    pts: &mut [WarpPoint],
    rings: &[SignedRing],
    cell: CellBounds,
    depth: u32,
) -> Result<(), String> {
    if pts.is_empty() {
        return Ok(());
    }

    let local_rings = clip_rings(rings, cell);
    if local_rings.is_empty() {
        return Err(format!(
            "{} point(s) routed into a cell with no geometry (depth {depth})",
            pts.len()
        ));
    }

    if depth == LEAF_DEPTH {
        let c = leaf_centroid(&local_rings, cell);
        for p in pts.iter_mut() {
            p.lon = c.x;
            p.lat = c.y;
        }
        return Ok(());
    }

    let quads = split_cell(cell);
    let [a0, a1, a2, a3] =
        quads.map(|q| calculate_clipped_area(&local_rings, q.xmin, q.xmax, q.ymin, q.ymax));
    let total = a0 + a1 + a2 + a3;
    if !total.is_finite() || total <= 0.0 {
        return Err(format!("no child cell with positive area (depth {depth})"));
    }

    let (a_xl, a_xh) = (a0 + a2, a1 + a3);

    for p in pts.iter_mut() {
        let (right, u1) = warp_pick(p.u1, a_xl, a_xh);
        let (a_lo, a_hi) = if right { (a1, a3) } else { (a0, a2) };
        let (top, u2) = warp_pick(p.u2, a_lo, a_hi);
        p.u1 = u1;
        p.u2 = u2;
        p.q = right as u8 + 2 * top as u8;
    }

    // Group points by child; each child then recurses on its own slice.
    pts.sort_unstable_by_key(|p| p.q);
    let mut rest: &mut [WarpPoint] = pts;
    for (k, quad) in quads.iter().enumerate() {
        let i = rest.partition_point(|p| p.q as usize == k);
        let (group, tail) = std::mem::take(&mut rest).split_at_mut(i);
        rest = tail;
        route_warp(group, &local_rings, *quad, depth + 1)?;
    }
    Ok(())
}

// ---------------------------------------------------------------------------
// Index plan (acceptance-sampling acceleration)
// ---------------------------------------------------------------------------

/// Axis-aligned region of the unit square (u, v) = (x / 2^32, y / 2^32) that
/// contains every candidate the polygon bounding-box filter can accept.
/// It is padded by a small absolute margin so that pruning is conservative.
pub(crate) struct UnitRegion {
    pub u_lo: f64,
    pub u_hi: f64,
    pub v_lo: f64,
    pub v_hi: f64,
}

impl UnitRegion {
    /// Does the dyadic cell (cx, cy) at quadtree `level` (cell side 2^-level)
    /// meet the region? Exact for level <= 52.
    #[inline]
    pub(crate) fn intersects_cell(&self, cx: u64, cy: u64, level: u32) -> bool {
        let side = 1.0 / (1u64 << level) as f64;
        cx as f64 * side <= self.u_hi
            && (cx + 1) as f64 * side >= self.u_lo
            && cy as f64 * side <= self.v_hi
            && (cy + 1) as f64 * side >= self.v_lo
    }
}

/// The indices to visit: `i = pass * 4^log4_period + r` for `r` in `residues`
/// (sorted ascending, each < 4^log4_period) and `pass = 0, 1, 2, ...`.
pub(crate) struct IndexPlan {
    pub log4_period: u32,
    pub residues: Vec<u64>,
    /// `residues.len() / 4^log4_period`: the share of indices that is visited.
    pub fraction: f64,
}

impl IndexPlan {
    /// Visit every index.
    pub(crate) fn all() -> Self {
        Self {
            log4_period: 0,
            residues: vec![0],
            fraction: 1.0,
        }
    }
}

// ---------------------------------------------------------------------------
// Sequence abstraction
// ---------------------------------------------------------------------------

/// A scrambled 2-D point sequence. This is everything the sampling engine
/// needs from a sequence: all three algorithms (acceptance, routing, warp)
/// consume only the 32-bit fixed-point pair (x, y) of element `index`.
///
/// * acceptance / warp use `x / 2^32` and `y / 2^32` directly;
/// * routing uses `morton_interleave(x, y)` as a 1-D base-4 digit string.
pub(crate) trait Sequence {
    /// One past the largest index the sequence can produce. Acceptance
    /// sampling fails with an error instead of passing an index >= this.
    /// Must not exceed 2^53, so that ranks and scan counts stay exactly
    /// representable as R doubles.
    const INDEX_LIMIT: u64;

    /// Refuse acceptance sampling when the expected number of *evaluated*
    /// candidates exceeds this (a run-time guard).
    const MAX_EXPECTED_SCAN: f64;

    /// Optional acceleration of acceptance sampling: the subset of indices
    /// that can land in `region`. The scan then visits only the indices
    /// `i = pass * 4^k + r` with `r` in the plan, in increasing order, so the
    /// accepted points and their ranks are identical to a scan of every
    /// index. The default plan visits every index.
    fn index_plan(&self, _region: &UnitRegion) -> IndexPlan {
        IndexPlan::all()
    }

    /// Scrambled coordinates of element `index` (< `INDEX_LIMIT`), as
    /// fractions of 2^32 in [0, 1).
    fn xy(&self, index: u64) -> (u32, u32);
}

/// Owen-scrambled Sobol sequence (dimensions 0 and 1).
struct SobolSeq {
    seed_x: u32,
    seed_y: u32,
}

impl SobolSeq {
    fn new(seed: u64) -> Self {
        let seeds = dim_seeds(seed);
        Self {
            seed_x: seeds[0],
            seed_y: seeds[1],
        }
    }
}

impl Sequence for SobolSeq {
    /// The Sobol direction vectors cover 2^32 indices.
    const INDEX_LIMIT: u64 = 1 << 32;
    /// At ~8.5e6 scans/s, 1e9 is about 2 minutes.
    const MAX_EXPECTED_SCAN: f64 = 1.0e9;

    #[inline]
    fn xy(&self, index: u64) -> (u32, u32) {
        // The Sobol direction vectors cover 2^32 indices.
        debug_assert!(index <= u32::MAX as u64, "Sobol index exceeds 2^32");
        let index = index as u32;
        (
            owen_scramble(sobol_raw(index, 0), self.seed_x),
            owen_scramble(sobol_raw(index, 1), self.seed_y),
        )
    }
}

/// Validate the seed (whole number in [0, 2^53)) and convert it to u64.
pub(crate) fn check_seed(seed: f64) -> extendr_api::Result<u64> {
    if !(seed.is_finite() && seed >= 0.0 && seed.fract() == 0.0 && seed < 9_007_199_254_740_992.0) {
        return Err(Error::Other(
            "seed must be a whole number in [0, 2^53)".into(),
        ));
    }
    Ok(seed as u64)
}

// ---------------------------------------------------------------------------
// Rank column
// ---------------------------------------------------------------------------

/// The `rank` column: an R integer when it fits, otherwise a double (exact up
/// to 2^53).
enum Ranks {
    Int(Vec<i32>),
    Real(Vec<f64>),
}

fn pack_ranks(indices: &[u64]) -> extendr_api::Result<Ranks> {
    let max = indices.iter().copied().max().unwrap_or(0);
    if max <= i32::MAX as u64 {
        Ok(Ranks::Int(indices.iter().map(|&r| r as i32).collect()))
    } else if max < MAX_EXACT_RANK {
        Ok(Ranks::Real(indices.iter().map(|&r| r as f64).collect()))
    } else {
        Err(Error::Other(
            "Sequence rank exceeds 2^53 and cannot be returned exactly.".into(),
        ))
    }
}

// ---------------------------------------------------------------------------
// Unified Public Entry Point
// ---------------------------------------------------------------------------

#[extendr]
pub fn sample_sobol_from_wkb(
    wkb_bytes: &[u8],
    n: i32,
    seed: f64,
    master_bbox: Robj,
    algorithm: &str,
) -> extendr_api::Result<Robj> {
    let seq = SobolSeq::new(check_seed(seed)?);
    sample_from_wkb(&seq, wkb_bytes, n, seed, master_bbox, algorithm)
}

/// Shared engine: geometry handling, sequence domain, and the three
/// algorithms, generic over the point sequence.
pub(crate) fn sample_from_wkb<S: Sequence>(
    seq: &S,
    wkb_bytes: &[u8],
    n: i32,
    seed: f64,
    master_bbox: Robj,
    algorithm: &str,
) -> extendr_api::Result<Robj> {
    if n <= 0 {
        return Err(Error::Other("n must be >= 1".into()));
    }
    let target_n = n as usize;

    // Decode WKB
    let wkb_obj =
        Wkb::try_new(wkb_bytes).map_err(|e| Error::Other(format!("WKB parse failed: {e}")))?;
    let geom = wkb_obj.to_geometry();

    // Validate the geometry type first, so that e.g. a MULTILINESTRING gets a
    // clear error instead of a misleading "no bounding box" failure.
    let signed_rings = extract_signed_rings(&geom)?;

    let bbox_geom = bounding_rect_geom(&geom)
        .ok_or_else(|| Error::Other("Geometry is empty: it has no coordinates".into()))?;

    let (poly_xmin, poly_ymin, poly_xmax, poly_ymax) = (
        bbox_geom.min().x,
        bbox_geom.min().y,
        bbox_geom.max().x,
        bbox_geom.max().y,
    );

    // Sequence Domain resolution
    let (seq_xmin, seq_ymin, seq_xmax, seq_ymax) = if !master_bbox.is_null() {
        let v = master_bbox.as_real_vector().ok_or_else(|| {
            Error::Other("master_bbox must be a numeric vector of length 4".into())
        })?;
        if v.len() != 4 {
            return Err(Error::Other(
                "master_bbox must contain exactly 4 elements: c(xmin, ymin, xmax, ymax)".into(),
            ));
        }
        (v[0], v[1], v[2], v[3])
    } else {
        (poly_xmin, poly_ymin, poly_xmax, poly_ymax)
    };

    if !(seq_xmin < seq_xmax && seq_ymin < seq_ymax)
        || seq_xmin < LON_MIN
        || seq_xmax > LON_MAX
        || seq_ymin < -90.0
        || seq_ymax > 90.0
    {
        return Err(Error::Other(
            "master_bbox is invalid or outside WGS-84 bounds".into(),
        ));
    }

    // Check intersection between sequence box and polygon box
    if seq_xmax < poly_xmin || seq_xmin > poly_xmax || seq_ymax < poly_ymin || seq_ymin > poly_ymax
    {
        return Err(Error::Other(
            "master_bbox and geometry bounding box do not intersect".into(),
        ));
    }

    let root_cell = CellBounds {
        xmin: seq_xmin,
        xmax: seq_xmax,
        ymin: lat_to_s(seq_ymin),
        ymax: lat_to_s(seq_ymax),
    };

    // Exact polygon area (equal-area plane) inside the sequence domain. Used by
    // both algorithms: routing needs it as the CDF total, acceptance uses it to
    // fail fast on empty overlap and on hopeless scan costs.
    let total_area = calculate_clipped_area(
        &signed_rings,
        root_cell.xmin,
        root_cell.xmax,
        root_cell.ymin,
        root_cell.ymax,
    );
    if !(total_area.is_finite() && total_area > 0.0) {
        return Err(Error::Other(
            "Geometry has zero computable area inside master_bbox".into(),
        ));
    }

    let (lons, lats, indices, indices_scanned, acceptance_rate) = match algorithm {
        "acceptance sampling" | "acceptance" => {
            // Expected Sobol indices to scan: n / fill, with fill the share of the
            // sequence domain covered by the polygon (equal-area plane).
            let root_area = (root_cell.xmax - root_cell.xmin) * (root_cell.ymax - root_cell.ymin);
            let expected_scan = target_n as f64 * root_area / total_area;
            let lon_range = root_cell.xmax - root_cell.xmin;
            let s_range = root_cell.ymax - root_cell.ymin;

            // The part of the sequence's unit square that the bounding-box
            // filter below can accept, padded by 1e-9 (degrees / authalic
            // units) so that the plan never prunes a candidate the filter
            // would have accepted.
            let (m_lon, m_s) = (1.0e-9 / lon_range, 1.0e-9 / s_range);
            let region = UnitRegion {
                u_lo: ((poly_xmin - root_cell.xmin) / lon_range - m_lon).max(0.0),
                u_hi: ((poly_xmax - root_cell.xmin) / lon_range + m_lon).min(1.0),
                v_lo: ((lat_to_s(poly_ymin) - root_cell.ymin) / s_range - m_s).max(0.0),
                v_hi: ((lat_to_s(poly_ymax) - root_cell.ymin) / s_range + m_s).min(1.0),
            };
            let plan = seq.index_plan(&region);
            if plan.residues.is_empty() {
                return Err(Error::Other(
                    "sequence index plan is empty: no candidate can fall inside the geometry"
                        .into(),
                ));
            }

            // Cost guard on the candidates that are actually evaluated.
            let expected_evals = expected_scan * plan.fraction;
            if expected_evals > S::MAX_EXPECTED_SCAN {
                return Err(Error::Other(format!(
                    "acceptance sampling would need about {:.1e} sequence indices \
                     (limit {:.1e}): the geometry covers too small a part of the \
                     sequence domain. Use algorithm = \"routing\" or a smaller \
                     master_bbox.",
                    expected_evals,
                    S::MAX_EXPECTED_SCAN
                )));
            }
            // Variance room below the hard index limit of the sequence.
            if expected_scan > 0.25 * S::INDEX_LIMIT as f64 {
                return Err(Error::Other(format!(
                    "acceptance sampling would reach sequence index {:.1e}, close to \
                     the sequence limit {:.1e}: the geometry covers too small a part \
                     of the sequence domain. Use algorithm = \"routing\" or a smaller \
                     master_bbox.",
                    expected_scan,
                    S::INDEX_LIMIT as f64
                )));
            }
            // Built after the guards so hopeless requests fail fast.
            let locator = PointLocator::new(&geom);

            let mut lons = Vec::with_capacity(target_n);
            let mut lats = Vec::with_capacity(target_n);
            let mut indices: Vec<u64> = Vec::with_capacity(target_n);

            let period: u64 = 1u64 << (2 * plan.log4_period);
            let limit_err = || {
                Error::Other(format!(
                    "Sequence index limit ({}) reached: geometry is too sparse \
                     relative to bounding box. Use algorithm = \"routing\" or a \
                     smaller master_bbox.",
                    S::INDEX_LIMIT
                ))
            };

            // Indices are visited in increasing order, so the accepted points
            // are those of a scan of every index; the plan only skips indices
            // whose candidate lies outside the bounding box.
            let mut last_index: u64 = 0;
            let poly_smin = lat_to_s(poly_ymin);
            let poly_smax = lat_to_s(poly_ymax);
            'scan: for pass in 0u64.. {
                let base = pass
                    .checked_mul(period)
                    .filter(|&b| b < S::INDEX_LIMIT)
                    .ok_or_else(limit_err)?;
                for &r in &plan.residues {
                    let idx = base + r;
                    if idx >= S::INDEX_LIMIT {
                        return Err(limit_err());
                    }
                    let (sx, sy) = seq.xy(idx);

                    // division by 2^32 for double precision, floating point representation
                    let u = sx as f64 * (1.0 / 4_294_967_296.0);
                    let v = sy as f64 * (1.0 / 4_294_967_296.0);

                    let cand_lon = root_cell.xmin + u * lon_range;
                    let cand_s = root_cell.ymin + v * s_range;

                    // Bounding box pre-filter
                    if cand_lon < poly_xmin
                        || cand_lon > poly_xmax
                        || cand_s < poly_smin
                        || cand_s > poly_smax
                    {
                        continue;
                    }
                    let cand_lat = s_to_lat(cand_s);
                    if locator.contains(cand_lon, cand_lat) {
                        lons.push(cand_lon);
                        lats.push(cand_lat);
                        indices.push(idx);
                        if lons.len() == target_n {
                            last_index = idx;
                            break 'scan;
                        }
                    }
                }
            }

            // Virtual scan length: the number of indices of the full sequence
            // up to and including the last accepted one (as for a plain scan).
            let scanned = (last_index + 1) as f64;
            let acc_rate = target_n as f64 / scanned;
            (lons, lats, indices, scanned, acc_rate)
        }
        "routing" => {
            let mut targets = Vec::with_capacity(target_n);
            for i in 0..target_n {
                let (sx, sy) = seq.xy(i as u64);
                let m64 = morton_interleave(sx, sy);

                let u = (m64 >> 11) as f64 / (1u64 << 53) as f64;
                targets.push(TargetPoint {
                    id: i,
                    offset: u * total_area,
                    lon: f64::NAN,
                    lat: f64::NAN,
                });
            }
            targets.sort_by(|a, b| a.offset.total_cmp(&b.offset)); // no NaN panic
            route(&mut targets, &signed_rings, root_cell, 1)
                .map_err(|e| Error::Other(format!("routing failed: {e}")))?;
            if targets
                .iter()
                .any(|t| !t.lon.is_finite() || !t.lat.is_finite())
            {
                return Err(Error::Other(
                    "routing produced non-finite coordinates".into(),
                ));
            }
            targets.sort_by_key(|t| t.id);

            let lons: Vec<f64> = targets.iter().map(|t| t.lon).collect();
            let lats: Vec<f64> = targets.iter().map(|t| s_to_lat(t.lat)).collect();
            let indices: Vec<u64> = targets.iter().map(|t| t.id as u64).collect();

            (lons, lats, indices, target_n as f64, 1.0)
        }
        "warp" => {
            let mut targets = Vec::with_capacity(target_n);
            for i in 0..target_n {
                let (sx, sy) = seq.xy(i as u64);
                targets.push(WarpPoint {
                    id: i,
                    u1: sx as f64 * INV_2_32,
                    u2: sy as f64 * INV_2_32,
                    q: 0,
                    lon: f64::NAN,
                    lat: f64::NAN,
                });
            }
            route_warp(&mut targets, &signed_rings, root_cell, 1)
                .map_err(|e| Error::Other(format!("warp routing failed: {e}")))?;
            if targets
                .iter()
                .any(|t| !t.lon.is_finite() || !t.lat.is_finite())
            {
                return Err(Error::Other(
                    "warp routing produced non-finite coordinates".into(),
                ));
            }
            targets.sort_by_key(|t| t.id);

            let lons: Vec<f64> = targets.iter().map(|t| t.lon).collect();
            let lats: Vec<f64> = targets.iter().map(|t| s_to_lat(t.lat)).collect();
            let indices: Vec<u64> = targets.iter().map(|t| t.id as u64).collect();

            (lons, lats, indices, target_n as f64, 1.0)
        }
        other => {
            return Err(Error::Other(format!(
                "Unknown algorithm: '{other}'. Expected 'acceptance sampling', \
                 'routing' or 'warp'."
            )));
        }
    };

    // `rank` is an R integer whenever every rank fits (always the case for
    // routing / warp, and for acceptance below 2^31 scanned indices), and a
    // double beyond that.
    let df: Robj = match pack_ranks(&indices)? {
        Ranks::Int(rank) => data_frame!(lon = lons, lat = lats, rank = rank),
        Ranks::Real(rank) => data_frame!(lon = lons, lat = lats, rank = rank),
    };
    let mut df_robj: Robj = df;
    df_robj.set_attrib("seed", seed)?;
    df_robj.set_attrib("n", n)?;
    df_robj.set_attrib("algorithm", algorithm)?;
    df_robj.set_attrib("bbox", r!([poly_xmin, poly_ymin, poly_xmax, poly_ymax]))?;
    df_robj.set_attrib(
        "sequence_bbox",
        r!([seq_xmin, seq_ymin, seq_xmax, seq_ymax]),
    )?;
    df_robj.set_attrib("indices_scanned", indices_scanned)?;
    df_robj.set_attrib("acceptance_rate", acceptance_rate)?;

    Ok(df_robj)
}

// ---------------------------------------------------------------------------
// Unit tests
// ---------------------------------------------------------------------------

#[cfg(test)]
mod tests {
    use super::*;
    use geo::algorithm::intersects::Intersects;
    use geo::{MultiPolygon, Polygon};

    #[inline]
    fn sample_sobol(index: u32, dimension: usize, seed: u32) -> f64 {
        let raw = sobol_raw(index, dimension);
        let scrambled = owen_scramble(raw, seed);
        scrambled as f64 * (1.0 / 4_294_967_296.0_f64)
    }

    // ── Direction vector correctness ─────────────────────────────────────────

    #[test]
    fn ranks_are_integer_when_they_fit_and_double_beyond() {
        assert!(matches!(pack_ranks(&[]), Ok(Ranks::Int(_))));
        assert!(matches!(
            pack_ranks(&[0, 5, i32::MAX as u64]),
            Ok(Ranks::Int(_))
        ));
        match pack_ranks(&[0, i32::MAX as u64 + 1, 1 << 40]).unwrap() {
            Ranks::Real(v) => assert_eq!(v, vec![0.0, 2_147_483_648.0, 1_099_511_627_776.0]),
            Ranks::Int(_) => panic!("expected a double rank"),
        }
        assert!(pack_ranks(&[MAX_EXACT_RANK]).is_err());
    }

    #[test]
    fn dim0_is_van_der_corput() {
        // Van der Corput base-2: 0, 1/2, 1/4, 3/4, 1/8, 5/8, 3/8, 7/8
        let expected = [0.0, 0.5, 0.25, 0.75, 0.125, 0.625, 0.375, 0.875];
        for (i, &exp) in expected.iter().enumerate() {
            let got = sobol_raw(i as u32, 0) as f64 / 4_294_967_296.0;
            assert!(
                (got - exp).abs() < 1e-12,
                "dim 0 index {}: expected {}, got {}",
                i,
                exp,
                got
            );
        }
    }

    #[test]
    fn all_dims_pairwise_distinct() {
        // Every pair of dims must produce a different raw sequence over 64 points.
        for d1 in 0..5usize {
            for d2 in (d1 + 1)..5usize {
                let s1: Vec<u32> = (0..64).map(|i| sobol_raw(i, d1)).collect();
                let s2: Vec<u32> = (0..64).map(|i| sobol_raw(i, d2)).collect();
                assert_ne!(s1, s2, "dims {} and {} produce identical sequences", d1, d2);
            }
        }
    }

    // ── Scramble properties ──────────────────────────────────────────────────

    #[test]
    fn sample_sobol_in_unit_interval() {
        for dim in 0..5usize {
            for idx in 0..1024u32 {
                let v = sample_sobol(idx, dim, 0xdeadbeef);
                assert!(
                    (0.0..1.0).contains(&v),
                    "dim {} index {}: {} out of [0,1)",
                    dim,
                    idx,
                    v
                );
            }
        }
    }

    #[test]
    fn sample_sobol_deterministic() {
        for dim in 0..5usize {
            for idx in 0..64u32 {
                assert_eq!(
                    sample_sobol(idx, dim, 42),
                    sample_sobol(idx, dim, 42),
                    "dim {} index {}: not deterministic",
                    dim,
                    idx
                );
            }
        }
    }

    #[test]
    fn different_seeds_produce_different_streams() {
        for dim in 0..5usize {
            let s0: Vec<f64> = (0..32).map(|i| sample_sobol(i, dim, 0)).collect();
            let s1: Vec<f64> = (0..32).map(|i| sample_sobol(i, dim, 1)).collect();
            assert_ne!(s0, s1, "seed 0 and seed 1 gave same stream for dim {}", dim);
        }
    }

    // ── Seed independence ────────────────────────────────────────────────────
    #[test]
    fn dim_seeds_distinct_and_nonzero_for_seed_zero() {
        let s = dim_seeds(0);
        for i in 0..N_DIMS {
            assert_ne!(s[i], 0);
            for j in (i + 1)..N_DIMS {
                assert_ne!(s[i], s[j], "dims {i} and {j} share a scramble seed");
            }
        }
    }

    #[test]
    fn dim_seeds_vary_across_global_seeds() {
        for dim in 0..N_DIMS {
            assert_ne!(dim_seeds(0)[dim], dim_seeds(1)[dim]);
        }
    }

    /// Regression test for the old fold+lk_hash seeding, where small integer seeds
    /// shared the same coarse-level scramble and produced near-identical points.
    /// Old code: mean |du| ≈ 0.13; well-mixed seeds: ≈ 0.28.
    #[test]
    fn adjacent_seeds_are_decorrelated() {
        let mut total = 0.0;
        for s in 0..64u64 {
            let (a, b) = (dim_seeds(s)[0], dim_seeds(s + 1)[0]);
            total += (0..64u32)
                .map(|i| {
                    let u = |sd| owen_scramble(sobol_raw(i, 0), sd) as f64 / 4_294_967_296.0;
                    (u(a) - u(b)).abs()
                })
                .sum::<f64>()
                / 64.0;
        }
        let mean = total / 64.0;
        assert!(
            mean > 0.2,
            "adjacent seeds look correlated: mean |du| = {mean}"
        );
    }

    // ── Prefix stability ─────────────────────────────────────────────────────

    #[test]
    fn prefix_of_stream_is_stable() {
        let seed = 0xabcd_1234u32;
        let short: Vec<f64> = (0..100).map(|i| sample_sobol(i, 0, seed)).collect();
        let long: Vec<f64> = (0..200).map(|i| sample_sobol(i, 0, seed)).collect();
        assert_eq!(
            &short[..],
            &long[..100],
            "first 100 values differ between n=100 and n=200 runs"
        );
    }

    /// (s, a, initial m) for dims 1..=4, from new-joe-kuo-6.21201 (rows d=2..5).
    const JK_PARAMS: [(usize, u32, &[u32]); 4] = [
        (1, 0, &[1]),
        (2, 1, &[1, 3]),
        (3, 1, &[1, 3, 1]),
        (3, 2, &[1, 1, 1]),
    ];

    fn vectors_from_recurrence(s: usize, a: u32, m_init: &[u32]) -> [u32; 32] {
        let mut m = [0u32; 32];
        m[..s].copy_from_slice(m_init);
        for k in s..32 {
            let mut new = m[k - s] ^ (m[k - s] << s);
            for i in 1..s {
                if (a >> (s - 1 - i)) & 1 == 1 {
                    new ^= m[k - i] << i;
                }
            }
            m[k] = new;
        }
        std::array::from_fn(|k| m[k] << (31 - k))
    }

    #[test]
    fn direction_vectors_match_joe_kuo_recurrence() {
        for (d, &(s, a, m)) in JK_PARAMS.iter().enumerate() {
            assert_eq!(
                DIRECTION_VECTORS[d + 1],
                vectors_from_recurrence(s, a, m),
                "dim {} deviates from its Joe-Kuo recurrence",
                d + 1
            );
        }
    }

    #[test]
    fn every_dim_is_one_dimensionally_stratified() {
        // Any valid Sobol dim puts the first 2^10 points one per 1/1024 stratum.
        for dim in 0..N_DIMS {
            let mut seen = vec![false; 1024];
            for i in 0..1024u32 {
                let b = (sobol_raw(i, dim) >> 22) as usize;
                assert!(!seen[b], "dim {dim}: stratum {b} hit twice");
                seen[b] = true;
            }
        }
    }
    fn route_u(geom: &Geometry, bb: (f64, f64, f64, f64), us: &[f64]) -> Vec<Point> {
        let rings = extract_signed_rings(geom).unwrap();
        let root = CellBounds {
            xmin: bb.0,
            xmax: bb.2,
            ymin: lat_to_s(bb.1),
            ymax: lat_to_s(bb.3),
        };
        let total = calculate_clipped_area(&rings, root.xmin, root.xmax, root.ymin, root.ymax);
        let mut t: Vec<TargetPoint> = us
            .iter()
            .enumerate()
            .map(|(id, u)| TargetPoint {
                id,
                offset: u * total,
                lon: f64::NAN,
                lat: f64::NAN,
            })
            .collect();
        t.sort_by(|a, b| a.offset.total_cmp(&b.offset));
        route(&mut t, &rings, root, 1).expect("routing failed");
        t.iter()
            .map(|p| Point::new(p.lon, s_to_lat(p.lat)))
            .collect()
    }

    fn grid_us(n: usize) -> Vec<f64> {
        let mut u: Vec<f64> = (0..n).map(|i| (i as f64 + 0.5) / n as f64).collect();
        u.push(0.0);
        u.push(1.0 - f64::EPSILON / 2.0); // extreme ends
        u
    }

    fn assert_all_inside(geom: &Geometry, pts: &[Point]) {
        for p in pts {
            assert!(
                p.x().is_finite() && p.y().is_finite(),
                "non-finite point {p:?}"
            );
            assert!(geom.intersects(p), "point outside geometry: {p:?}");
        }
    }

    #[test]
    fn routing_sliver_triangle_stays_inside() {
        let g = Geometry::Polygon(Polygon::new(
            LineString::from(vec![(0.0, 0.0), (10.0, 0.0), (10.0, 0.01), (0.0, 0.0)]),
            vec![],
        ));
        assert_all_inside(&g, &route_u(&g, (0.0, 0.0, 10.0, 0.01), &grid_us(2000)));
    }

    #[test]
    fn routing_respects_holes() {
        let g = Geometry::Polygon(Polygon::new(
            LineString::from(vec![
                (0.0, 0.0),
                (1.0, 0.0),
                (1.0, 1.0),
                (0.0, 1.0),
                (0.0, 0.0),
            ]),
            vec![LineString::from(vec![
                (0.25, 0.25),
                (0.75, 0.25),
                (0.75, 0.75),
                (0.25, 0.75),
                (0.25, 0.25),
            ])],
        ));
        let pts = route_u(&g, (0.0, 0.0, 1.0, 1.0), &grid_us(2000));
        assert_all_inside(&g, &pts);
        assert!(pts
            .iter()
            .all(|p| !(p.x() > 0.26 && p.x() < 0.74 && p.y() > 0.26 && p.y() < 0.74)));
    }

    #[test]
    fn routing_disjoint_parts_with_empty_gap() {
        let sq = |x: f64| {
            Polygon::new(
                LineString::from(vec![
                    (x, 0.0),
                    (x + 1.0, 0.0),
                    (x + 1.0, 1.0),
                    (x, 1.0),
                    (x, 0.0),
                ]),
                vec![],
            )
        };
        let g = Geometry::MultiPolygon(MultiPolygon(vec![sq(0.0), sq(50.0)]));
        assert_all_inside(&g, &route_u(&g, (0.0, 0.0, 51.0, 1.0), &grid_us(2000)));
    }

    fn warp_uv(geom: &Geometry, bb: (f64, f64, f64, f64), uv: &[(f64, f64)]) -> Vec<Point> {
        let rings = extract_signed_rings(geom).unwrap();
        let root = CellBounds {
            xmin: bb.0,
            xmax: bb.2,
            ymin: lat_to_s(bb.1),
            ymax: lat_to_s(bb.3),
        };
        let mut t: Vec<WarpPoint> = uv
            .iter()
            .enumerate()
            .map(|(id, &(u1, u2))| WarpPoint {
                id,
                u1,
                u2,
                q: 0,
                lon: f64::NAN,
                lat: f64::NAN,
            })
            .collect();
        route_warp(&mut t, &rings, root, 1).expect("warp routing failed");
        t.sort_by_key(|p| p.id);
        t.iter()
            .map(|p| Point::new(p.lon, s_to_lat(p.lat)))
            .collect()
    }

    fn grid_uv(n: usize) -> Vec<(f64, f64)> {
        let top = 1.0 - f64::EPSILON / 2.0;
        let mut v = Vec::new();
        for i in 0..n {
            for j in 0..n {
                v.push(((i as f64 + 0.5) / n as f64, (j as f64 + 0.5) / n as f64));
            }
        }
        v.extend([(0.0, 0.0), (top, top), (0.0, top), (top, 0.0)]);
        v
    }

    #[test]
    fn warp_is_identity_on_a_full_rectangle() {
        let g = Geometry::Polygon(Polygon::new(
            LineString::from(vec![
                (0.0, 0.0),
                (1.0, 0.0),
                (1.0, 1.0),
                (0.0, 1.0),
                (0.0, 0.0),
            ]),
            vec![],
        ));
        let (s0, s1) = (lat_to_s(0.0), lat_to_s(1.0));
        let uv = grid_uv(40);
        let pts = warp_uv(&g, (0.0, 0.0, 1.0, 1.0), &uv);
        for (p, &(u1, u2)) in pts.iter().zip(&uv) {
            assert!((p.x() - u1).abs() < 1e-7, "lon {} vs {}", p.x(), u1);
            let want = s_to_lat(s0 + u2 * (s1 - s0));
            assert!((p.y() - want).abs() < 1e-7, "lat {} vs {}", p.y(), want);
        }
    }

    #[test]
    fn warp_sliver_triangle_stays_inside() {
        let g = Geometry::Polygon(Polygon::new(
            LineString::from(vec![(0.0, 0.0), (10.0, 0.0), (10.0, 0.01), (0.0, 0.0)]),
            vec![],
        ));
        assert_all_inside(&g, &warp_uv(&g, (0.0, 0.0, 10.0, 0.01), &grid_uv(45)));
    }

    #[test]
    fn warp_respects_holes() {
        let g = Geometry::Polygon(Polygon::new(
            LineString::from(vec![
                (0.0, 0.0),
                (1.0, 0.0),
                (1.0, 1.0),
                (0.0, 1.0),
                (0.0, 0.0),
            ]),
            vec![LineString::from(vec![
                (0.25, 0.25),
                (0.75, 0.25),
                (0.75, 0.75),
                (0.25, 0.75),
                (0.25, 0.25),
            ])],
        ));
        let pts = warp_uv(&g, (0.0, 0.0, 1.0, 1.0), &grid_uv(45));
        assert_all_inside(&g, &pts);
        assert!(pts
            .iter()
            .all(|p| !(p.x() > 0.26 && p.x() < 0.74 && p.y() > 0.26 && p.y() < 0.74)));
    }

    #[test]
    fn warp_disjoint_parts_with_empty_gap() {
        let sq = |x: f64| {
            Polygon::new(
                LineString::from(vec![
                    (x, 0.0),
                    (x + 1.0, 0.0),
                    (x + 1.0, 1.0),
                    (x, 1.0),
                    (x, 0.0),
                ]),
                vec![],
            )
        };
        let g = Geometry::MultiPolygon(MultiPolygon(vec![sq(0.0), sq(50.0)]));
        assert_all_inside(&g, &warp_uv(&g, (0.0, 0.0, 51.0, 1.0), &grid_uv(45)));
    }

    #[test]
    fn warp_pick_never_selects_an_empty_side() {
        for &u in &[0.0, 0.3, 0.999_999, 1.0 - f64::EPSILON / 2.0] {
            let (hi, r) = warp_pick(u, 0.0, 2.0);
            assert!(hi && (0.0..1.0).contains(&r));
            let (hi, r) = warp_pick(u, 2.0, 0.0);
            assert!(!hi && (0.0..1.0).contains(&r));
        }
    }

    #[test]
    fn shoelace_is_precise_for_tiny_cells_far_from_origin() {
        let s = 1e-6;
        let (x, y) = (170.0, 0.9);
        let sq = [
            Coord { x, y },
            Coord { x: x + s, y },
            Coord { x: x + s, y: y + s },
            Coord { x, y: y + s },
        ];
        let rel = (shoelace_abs(&sq) - s * s).abs() / (s * s);
        assert!(rel < 1e-6, "relative area error {rel}");
    }

    #[test]
    fn non_polygonal_geometry_is_rejected_with_its_type_name() {
        let mls = Geometry::MultiLineString(geo::MultiLineString(vec![LineString::from(vec![
            (0.0, 0.0),
            (1.0, 1.0),
        ])]));
        assert_eq!(geometry_type_name(&mls), "MultiLineString");
        assert!(extract_signed_rings(&mls).is_err());

        let pt = Geometry::Point(Point::new(0.0, 0.0));
        assert!(extract_signed_rings(&pt).is_err());

        let mixed = Geometry::GeometryCollection(geo::GeometryCollection(vec![Geometry::Point(
            Point::new(0.0, 0.0),
        )]));
        assert!(extract_signed_rings(&mixed).is_err());
    }

    // ── PointLocator must agree with geo's `contains` ────────────────────────

    fn lcg(s: &mut u64) -> f64 {
        *s = s
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (*s >> 11) as f64 / (1u64 << 53) as f64
    }

    fn circle(cx: f64, cy: f64, r: f64, n: usize) -> LineString {
        let mut v: Vec<(f64, f64)> = (0..n)
            .map(|i| {
                let t = i as f64 / n as f64 * std::f64::consts::TAU;
                (cx + r * t.cos(), cy + r * t.sin())
            })
            .collect();
        v.push(v[0]);
        LineString::from(v)
    }

    fn assert_locator_matches_geo(g: &Geometry, bb: (f64, f64, f64, f64)) -> usize {
        let loc = PointLocator::new(g);
        let (mut s, mut hits) = (7u64, 0usize);
        for _ in 0..20_000 {
            let x = bb.0 + lcg(&mut s) * (bb.2 - bb.0);
            let y = bb.1 + lcg(&mut s) * (bb.3 - bb.1);
            let got = loc.contains(x, y);
            assert_eq!(got, geometry_contains(g, &Point::new(x, y)), "({x}, {y})");
            hits += got as usize;
        }
        hits
    }

    #[test]
    fn locator_large_polygon_with_hole_matches_geo() {
        let g = Geometry::Polygon(Polygon::new(
            circle(0.0, 0.0, 10.0, 2000),
            vec![circle(2.0, 1.0, 3.0, 500)],
        ));
        let hits = assert_locator_matches_geo(&g, (-11.0, -11.0, 11.0, 11.0));
        assert!(hits > 1000 && hits < 19_000);
    }

    #[test]
    fn locator_mixed_small_and_large_parts_match_geo() {
        let sq = |x: f64| {
            Polygon::new(
                LineString::from(vec![
                    (x, 0.0),
                    (x + 1.0, 0.0),
                    (x + 1.0, 1.0),
                    (x, 1.0),
                    (x, 0.0),
                ]),
                vec![],
            )
        };
        let g = Geometry::MultiPolygon(MultiPolygon(vec![
            sq(0.0),
            sq(5.0),
            Polygon::new(circle(20.0, 5.0, 4.0, 300), vec![]),
            Polygon::new(circle(20.0, 5.0, 1.0, 300), vec![]), // overlapping part
        ]));
        let hits = assert_locator_matches_geo(&g, (-1.0, -1.0, 26.0, 11.0));
        assert!(hits > 100);
    }
}

extendr_module! {
    mod sobol;
    fn sample_sobol_from_wkb;
}
