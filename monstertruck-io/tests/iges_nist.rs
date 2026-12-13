//! End-to-end checks for a small public IGES 4.0 source document.
//!
//! The 28 MB upstream assembly fixture lives in the external regression corpus;
//! this test exercises the decoder, loss reporting and named body refusals
//! without embedding a large binary-sized text asset in this repository.

#![cfg(feature = "iges")]

use monstertruck_io::{Error, iges};

fn fixture() -> std::path::PathBuf {
    std::path::Path::new(env!("CARGO_MANIFEST_DIR")).join("tests/fixtures/iges/nist-ex1.iges")
}

#[test]
fn iges_4_0_reaches_conversion_and_refuses_only_unsupported_wire() {
    let recovered = iges::from_path(fixture()).expect("cadmpeg reads IGES 4.0");
    assert!(recovered.bodies.is_empty());
    assert_eq!(recovered.refused.len(), 1, "{}", recovered.summary());
    let refusal = &recovered.refused[0];
    assert_eq!(refusal.kind, "wire");
    assert!(
        matches!(
            refusal.reason,
            Error::UnsupportedBodyKind { kind: "wire", .. }
        ),
        "unexpected refusal: {}",
        refusal.reason
    );
}

#[test]
fn successful_iges_decode_preserves_loss_details() {
    let recovered = iges::from_path(fixture()).expect("IGES 4.0 decodes");
    assert!(
        !recovered.losses.is_empty(),
        "the source deliberately exercises partial decoder losses"
    );
    // Compare with the public codec report, including both codec-specific
    // and shared decode losses. A format-prefix assumption drops valid
    // quarantine diagnostics from the newer decoder.
    use cadmpeg_core::decode::DecodeDepth;
    use cadmpeg_ir::codec::{Codec, DecodeOptions};
    let mut file = std::fs::File::open(fixture()).expect("open source");
    let decoded = cadmpeg_codec_iges::IgesCodec
        .decode(
            &mut file,
            &DecodeOptions {
                depth: DecodeDepth::Geometry,
                ..DecodeOptions::default()
            },
        )
        .expect("decode source directly");
    let expected = &decoded.report().losses;
    assert_eq!(recovered.losses.len(), expected.len());
    for (actual, original) in recovered.losses.iter().zip(expected) {
        assert_eq!(actual.code, original.code.to_string());
        assert_eq!(actual.message, original.message);
        assert_eq!(actual.provenance, original.provenance);
        assert_eq!(
            format!("{:?}", actual.severity),
            format!("{:?}", original.severity)
        );
        assert!(!actual.message.is_empty());
    }
    assert!(
        recovered
            .losses
            .iter()
            .any(|loss| loss.code == "decode/record.unreadable"),
        "the fixture exercises quarantined source records"
    );
}

#[test]
fn strict_iges_import_still_names_the_wire_refusal() {
    let err = iges::all_bodies_from_path(fixture())
        .expect_err("a strict import must reject an unsupported wire");
    assert!(
        matches!(err, Error::UnsupportedBodyKind { kind: "wire", .. }),
        "unexpected strict refusal: {err}"
    );
}
