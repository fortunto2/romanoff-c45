use std::process::Command;

#[test]
fn reject_ambiguous_missing_and_duplicate_orders() {
    // Base 3 has two order-78 units and no order-2 unit. Checking the
    // total count alone used to accept 78,2 with denominator 78^2.
    for (orders, error) in [
        ("78,2", "expected exactly one unit of order 78"),
        ("8,2", "expected exactly one unit of order 2"),
        ("8,8", "duplicate requested order 8"),
    ] {
        let output = Command::new(env!("CARGO_BIN_EXE_h1"))
            .current_dir(concat!(env!("CARGO_MANIFEST_DIR"), "/.."))
            .args(["solve", "3", "1", orders, "1"])
            .output()
            .unwrap();
        let stderr = String::from_utf8_lossy(&output.stderr);
        assert!(!output.status.success(), "accepted {orders}");
        assert!(stderr.contains(error), "{orders}: {stderr}");
    }
}
