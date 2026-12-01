//! A flux published once a window is shared over a subcycling domain's substeps, as a plain
//! channel's amount is.
//!
//! `Exchange::take_share` gave each substep of a window `amount·h/left` of a plain channel, against
//! the time remaining, and the last substep the remainder; `Exchange::take_on` gave a flux whole
//! to whoever asked first. A domain subcycling under `Schedule::Multirate` took the window's flux
//! on its first substep and stepped the rest with nothing arriving: a bar of 61 cells heated on its
//! middle face ended a 0.2 s run with that cell at 0.1129 K and its neighbours at 0.1384 K, and the
//! library's beam read its settled hot spot 12% low at a 10 ms window, a figure a test held as the
//! window's own error. `Exchange::take_share_on` is the face-by-face counterpart.
//!
//! # What is checked against what
//!
//! **A plain channel.** One face carrying the joules a plain channel carries is given what the
//! plain channel gives, to the bit, substep by substep, on every schedule tried, including one
//! that publishes again in the middle of the window. That makes `take_share`'s claims — the
//! remainder on the last substep, a channel left empty to the last bit — this one's as well.
//!
//! **The time.** Each face's part is its own amount times `h/left`, so on equal substeps every
//! face gets `v/n` within the rounding of that product; a face's parts sum back to what was on it;
//! and the faces end empty, so an audit with no tolerance at all passes.

use pantometry_core::units::{Area, Time};
use pantometry_core::{Exchange, Flux, Interface};

/// The interval every test covers.
const WINDOW: f64 = 1.0;

/// Substeps that sum to the window, and do not divide it evenly: a schedule the scheduler makes
/// when it plans again in the middle of a window.
const UNEVEN: [f64; 5] = [0.3, 0.125, 0.2, 0.0625, 0.3125];

fn face(name: &str, faces: usize) -> Interface {
    Interface::uniform(name, faces, Area::from_si(1e-4))
}

fn equal(n: usize) -> Vec<f64> {
    vec![WINDOW / n as f64; n]
}

/// **One face is a plain channel.** The same joules on a plain channel and on a one-face flux, the
/// same substeps, and the same share from each, to the bit — on equal substeps from one to twelve,
/// on uneven ones, and with more published halfway through, which a share against the time left
/// takes in its stride.
///
/// Both on one channel name, `"heat"`, as `Bar1D` takes both, so the two must keep their time
/// apart; and for two windows on one bus, so the second must start its time afresh.
#[test]
fn one_face_is_given_what_a_plain_channel_is_to_the_bit() {
    let one = face("one", 1);
    let mut schedules: Vec<Vec<f64>> = (1..=12).map(equal).collect();
    schedules.push(UNEVEN.to_vec());
    for (k, substeps) in schedules.iter().enumerate() {
        for again in [false, true] {
            let mut bus = Exchange::new();
            for window in 0..2 {
                bus.covering(Time::from_si(WINDOW));
                bus.publish("heat", 0.7);
                bus.publish_on(&one, "heat", &Flux::from_faces(vec![0.7]))
                    .unwrap();
                for (i, &h) in substeps.iter().enumerate() {
                    if again && i == substeps.len() / 2 {
                        bus.publish("heat", 0.31);
                        bus.publish_on(&one, "heat", &Flux::from_faces(vec![0.31]))
                            .unwrap();
                    }
                    let plain = bus.take_share("heat", Time::from_si(h));
                    let spatial = bus.take_share_on(&one, "heat", Time::from_si(h)).unwrap();
                    assert_eq!(
                        spatial.total().to_bits(),
                        plain.to_bits(),
                        "schedule {k}, window {window}, substep {i}, published again {again}: \
                         the face was given {} where the plain channel gave {plain}",
                        spatial.total()
                    );
                }
                assert_eq!(
                    bus.peek("heat"),
                    0.0,
                    "schedule {k}, window {window}: the plain channel is empty"
                );
                assert!(
                    bus.peek_on(&one, "heat").is_none(),
                    "schedule {k}, window {window}: the face is empty"
                );
                bus.audit_transfers("shared", 0.0)
                    .expect("nothing is left on either, to the last bit");
            }
        }
    }
}

/// **Two interfaces, one channel, two clocks.** A share is counted against the time its own
/// interface has left: a plate that has taken a quarter of the window does not shorten the window
/// for another plate on the same channel, whose first quarter is still a quarter of its whole.
#[test]
fn two_interfaces_on_one_channel_keep_their_own_time() {
    let near = face("near", 2);
    let far = face("far", 2);
    let mut bus = Exchange::new();
    bus.covering(Time::from_si(WINDOW));
    bus.publish_on(&near, "heat", &Flux::from_faces(vec![0.8, 0.4]))
        .unwrap();
    bus.publish_on(&far, "heat", &Flux::from_faces(vec![2.0, 1.2]))
        .unwrap();
    let h = Time::from_si(0.25);
    let first = bus.take_share_on(&near, "heat", h).unwrap();
    assert_eq!(first.per_face(), &[0.2, 0.1]);
    let other = bus.take_share_on(&far, "heat", h).unwrap();
    assert_eq!(
        other.per_face(),
        &[0.5, 0.3],
        "the far plate's first quarter was counted against the near plate's time"
    );
}

/// **Each face its own part.** An uneven flux, with a face of nothing, one negative and one a
/// thousandth of the largest: on seven equal substeps each face is given `v/7` within the rounding
/// of `v·h/left`, a few ulp; its parts sum back to `v`; and every face ends empty.
#[test]
fn each_face_is_given_its_part_and_ends_empty() {
    let faces = [3.0, 0.0, -1.5, 1e-3];
    let plate = face("plate", faces.len());
    let mut bus = Exchange::new();
    bus.covering(Time::from_si(WINDOW));
    bus.publish_on(&plate, "heat", &Flux::from_faces(faces.to_vec()))
        .unwrap();
    let n = 7;
    let mut summed = [0.0f64; 4];
    for h in equal(n) {
        let part = bus.take_share_on(&plate, "heat", Time::from_si(h)).unwrap();
        assert_eq!(part.faces(), faces.len());
        for (j, &v) in faces.iter().enumerate() {
            // `v·h/left` with `left` counted down by the substeps, against `v/n`: each of the
            // product, the quotient and the remaining amount rounds once a substep, so a few ulp
            // of `v` and no more. The whole window on the first substep would give `v`, seven
            // times this.
            let want = v / n as f64;
            assert!(
                (part.at(j) - want).abs() <= 8.0 * f64::EPSILON * v.abs(),
                "face {j}: given {} of a substep where {want} is its part",
                part.at(j)
            );
            summed[j] += part.at(j);
        }
    }
    for (j, &v) in faces.iter().enumerate() {
        assert!(
            (summed[j] - v).abs() <= 8.0 * f64::EPSILON * v.abs(),
            "face {j}: its parts sum to {} of {v}",
            summed[j]
        );
    }
    assert!(bus.peek_on(&plate, "heat").is_none(), "the faces end empty");
    bus.audit_transfers("shared", 0.0)
        .expect("nothing is left on any face, to the last bit");
    // Counted on the interface and on the channel. Both are sums of seven totals of faces whose
    // magnitudes add to 4.501, the scale their rounding goes as; 8 ulp of it, as above.
    let total: f64 = summed.iter().sum();
    let scale = 8.0 * f64::EPSILON * faces.iter().map(|v: &f64| v.abs()).sum::<f64>();
    for (what, consumed) in [
        ("on the plate", bus.total_consumed_on(&plate, "heat")),
        ("on the channel", bus.total_consumed("heat")),
    ] {
        assert!(
            (consumed - total).abs() <= scale,
            "the bus counted {consumed} taken {what} against {total} given"
        );
    }
}

/// **A look is the take.** Before every substep the peek is what the take then gives, to the bit,
/// and looking twice changes nothing — the time left included, which a second look would see.
#[test]
fn a_look_is_what_the_take_gives_and_moves_nothing() {
    let plate = face("plate", 3);
    for substeps in [equal(4), UNEVEN.to_vec()] {
        let mut bus = Exchange::new();
        bus.covering(Time::from_si(WINDOW));
        bus.publish_on(&plate, "heat", &Flux::from_faces(vec![0.9, 0.1, 2.5]))
            .unwrap();
        for (i, &h) in substeps.iter().enumerate() {
            let dt = Time::from_si(h);
            let first = bus.peek_share_on(&plate, "heat", dt).unwrap();
            let second = bus.peek_share_on(&plate, "heat", dt).unwrap();
            assert_eq!(first, second, "substep {i}: two looks differ");
            let taken = bus.take_share_on(&plate, "heat", dt).unwrap();
            assert_eq!(first, taken, "substep {i}: the look was not the take");
        }
        assert!(bus.peek_on(&plate, "heat").is_none());
    }
}

/// **A flux on another grid is refused, and costs nothing.** Neither the look nor the take reads
/// it; the flux stays where it was offered, and the time does too: the next take on the right grid
/// is given the first substep's part, not the second's.
#[test]
fn a_flux_on_another_grid_is_refused_and_the_time_stays() {
    let three = face("plate", 3);
    let four = face("plate", 4);
    let mut bus = Exchange::new();
    bus.covering(Time::from_si(WINDOW));
    bus.publish_on(&three, "heat", &Flux::from_faces(vec![1.0, 2.0, 4.0]))
        .unwrap();
    let h = Time::from_si(0.25);
    for refusal in [
        bus.peek_share_on(&four, "heat", h).map(|_| ()),
        bus.take_share_on(&four, "heat", h).map(|_| ()),
    ] {
        let e = refusal.expect_err("four faces read a flux on three");
        assert_eq!(e.quantity, "face count (expected 4, found 3)");
        assert_eq!(e.site, "take from plate/heat");
    }
    assert_eq!(
        bus.peek_on(&three, "heat").map(|f| f.per_face().to_vec()),
        Some(vec![1.0, 2.0, 4.0]),
        "the flux is where it was offered, face by face"
    );
    let part = bus.take_share_on(&three, "heat", h).unwrap();
    assert_eq!(
        part.per_face(),
        &[0.25, 0.5, 1.0],
        "a refused take used none of the window's time"
    );
}

/// **Nothing on offer is zeros, and the time still passes.** A dark substep is given nothing, on
/// as many faces as the interface has, and a flux that arrives after it is shared over what is
/// left of the window — as a plain channel's would be, to the bit.
#[test]
fn a_dark_substep_is_given_zeros_and_its_time_passes() {
    let plate = face("plate", 2);
    let mut bus = Exchange::new();
    bus.covering(Time::from_si(WINDOW));
    let h = Time::from_si(0.25);
    let dark = bus.take_share_on(&plate, "heat", h).unwrap();
    assert_eq!(dark, Flux::zeros(2));
    let _ = bus.take_share("plain", h);
    bus.publish_on(&plate, "heat", &Flux::from_faces(vec![0.6, 0.6]))
        .unwrap();
    bus.publish("plain", 0.6);
    let part = bus.take_share_on(&plate, "heat", h).unwrap();
    let plain = bus.take_share("plain", h);
    assert_eq!(part.at(0).to_bits(), plain.to_bits());
    // A third of what arrived, with three quarters of the window left to carry it — by the
    // expression the share is, to the bit. Had the dark substep's time not passed it would be a
    // quarter, 0.15.
    assert_eq!(
        part.at(0).to_bits(),
        (0.6f64 * 0.25 / 0.75).to_bits(),
        "{}",
        part.at(0)
    );
}

/// **An unknown interval is the whole.** A bare bus has not been told what window it covers, so a
/// share has nothing to be a share of: it is the whole flux, taken, as `take_share` takes the whole
/// channel there.
#[test]
fn with_no_interval_the_share_is_the_whole() {
    let plate = face("plate", 2);
    let mut bus = Exchange::new();
    bus.publish_on(&plate, "heat", &Flux::from_faces(vec![0.3, 0.4]))
        .unwrap();
    let h = Time::from_si(0.1);
    assert_eq!(
        bus.peek_share_on(&plate, "heat", h).unwrap().per_face(),
        &[0.3, 0.4]
    );
    let all = bus.take_share_on(&plate, "heat", h).unwrap();
    assert_eq!(all.per_face(), &[0.3, 0.4]);
    assert!(bus.peek_on(&plate, "heat").is_none());
}
