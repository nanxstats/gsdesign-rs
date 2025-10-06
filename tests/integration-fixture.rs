mod common;

use gsdesign::{gridpts, h1, hupdate};

use common::{assert_close_slice, load_columns};

#[test]
fn gridpts_matches_reference() {
    let columns = load_columns("gridpts_r5_mu0.5_a-2_b2.txt");
    let expected_z = &columns[0];
    let expected_w = &columns[1];
    let grid = gridpts(5, 0.5, -2.0, 2.0).expect("gridpts reference run");
    assert_close_slice(&grid.points, expected_z);
    assert_close_slice(&grid.weights, expected_w);
}

#[test]
fn h1_matches_reference() {
    let columns = load_columns("h1_r5_theta0.5_info2_a-2_b2.txt");
    let expected_z = &columns[0];
    let expected_w = &columns[1];
    let expected_h = &columns[2];
    let grid = h1(5, 0.5, 2.0, -2.0, 2.0).expect("h1 reference run");
    assert_close_slice(&grid.points, expected_z);
    assert_close_slice(&grid.weights, expected_w);
    assert_close_slice(&grid.values, expected_h);
}

#[test]
fn hupdate_matches_reference() {
    let columns = load_columns("hupdate_r5_theta0.5_info2.5_thetaprev0.3_infoprev1.5_a-2_b2.txt");
    let expected_z = &columns[0];
    let expected_w = &columns[1];
    let expected_h = &columns[2];
    let gm1 = h1(5, 0.3, 1.5, -2.0, 2.0).expect("h1 previous");
    let grid = hupdate(5, 0.5, 2.5, -2.0, 2.0, 0.3, 1.5, &gm1).expect("hupdate reference run");
    assert_close_slice(&grid.points, expected_z);
    assert_close_slice(&grid.weights, expected_w);
    assert_close_slice(&grid.values, expected_h);
}
