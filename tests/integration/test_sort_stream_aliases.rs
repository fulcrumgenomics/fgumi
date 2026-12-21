//! Descriptor aliases must be rejected before consuming a repeated stream.

use rstest::rstest;
use std::fs;
use std::path::Path;
use std::process::{Command, Stdio};
use std::time::Duration;

use crate::helpers::wait_or_kill;

#[rstest]
#[case::stdin_descriptor("-", "/dev/fd/0", false)]
#[case::duplicated_descriptor("/dev/fd/0", "/dev/fd/3", false)]
#[case::stdin_duplicated_descriptor("-", "/dev/fd/3", false)]
#[case::symlink_to_descriptor("-", "/dev/fd/3", true)]
#[case::symlink_between_descriptors("/dev/fd/0", "/dev/fd/3", true)]
#[cfg_attr(target_os = "linux", case::proc_stdin("-", "/proc/self/fd/0", false))]
#[cfg_attr(target_os = "linux", case::proc_duplicate("-", "/proc/self/fd/3", true))]
fn repeated_descriptor_streams_fail_before_reading(
    #[case] first: &str,
    #[case] second: &str,
    #[case] symlink: bool,
) {
    let dir = tempfile::tempdir().unwrap();
    let alias = dir.path().join("alias");
    if symlink {
        std::os::unix::fs::symlink(second, &alias).unwrap();
    }
    let second = if symlink { alias.as_path() } else { Path::new(second) };
    let output = dir.path().join("out.bam");
    let stderr = dir.path().join("stderr");
    let mut child = Command::new("sh")
        .args(["-c", "exec 3<&0; exec \"$@\"", "stream-alias-test", env!("CARGO_BIN_EXE_fgumi")])
        .arg("sort")
        .arg("-i")
        .arg(first)
        .arg("-i")
        .arg(second)
        .arg("-o")
        .arg(&output)
        .args(["--order", "coordinate", "--threads", "2", "--max-memory", "16M"])
        .stdin(Stdio::piped())
        .stdout(Stdio::null())
        .stderr(fs::File::create(&stderr).unwrap())
        .spawn()
        .unwrap();
    // Keep the empty pipe's writer open: any attempt to read input must time out.
    let status = wait_or_kill(&mut child, Duration::from_secs(10));
    let message = fs::read_to_string(stderr).unwrap();
    let status =
        status.unwrap_or_else(|| panic!("read a repeated stream before rejecting it: {message}"));
    assert!(!status.success(), "repeated streams must fail");
    assert!(message.contains("listed more than once"), "{message}");
    assert!(!output.exists());
}
