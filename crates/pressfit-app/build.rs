//! Embeds the application icon in the Windows executable. Nothing to do elsewhere.

fn main() -> std::io::Result<()> {
    println!("cargo::rerun-if-changed=assets/pressfit.ico");
    #[cfg(windows)]
    if std::env::var("CARGO_CFG_TARGET_OS").as_deref() == Ok("windows") {
        winresource::WindowsResource::new()
            .set_icon("assets/pressfit.ico")
            .compile()?;
    }
    Ok(())
}
