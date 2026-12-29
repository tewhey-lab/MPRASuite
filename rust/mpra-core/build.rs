//! Builds minimap2 2.17 (vendored, unmodified) and the small C layer in csrc/.

fn main() {
    let mm2 = "../vendor/minimap2-2.17";
    println!("cargo:rerun-if-changed=csrc/mpra_mm2.c");
    println!("cargo:rerun-if-changed={mm2}");
    let arm = std::env::var("CARGO_CFG_TARGET_ARCH").as_deref() == Ok("aarch64");
    let base = || {
        let mut b = cc::Build::new();
        b.include(mm2)
            .define("HAVE_KALLOC", None)
            .opt_level(2)
            .warnings(false)
            .flag_if_supported("-fvisibility=hidden");
        if arm {
            b.include(format!("{mm2}/sse2neon")).flag("-fsigned-char");
        }
        b
    };
    let src = |names: &[&str]| names.iter().map(|n| format!("{mm2}/{n}.c")).collect::<Vec<_>>();

    // map.c is included by csrc/mpra_mm2.c; bseq.c and main.c are not needed
    base()
        .files(src(&[
            "kthread",
            "kalloc",
            "misc",
            "sketch",
            "sdust",
            "options",
            "index",
            "chain",
            "align",
            "hit",
            "format",
            "pe",
            "esterr",
            "splitidx",
            "ksw2_ll_sse",
        ]))
        .file("csrc/mpra_mm2.c")
        .compile("mpra_mm2");

    // the base-level aligners, as upstream's Makefile builds them
    let ksw = ["ksw2_extz2_sse", "ksw2_extd2_sse", "ksw2_exts2_sse"];
    if arm {
        base().define("KSW_SSE2_ONLY", None).define("__SSE2__", None).files(src(&ksw)).compile("mpra_ksw2");
    } else {
        base()
            .flag("-msse4.1")
            .define("KSW_CPU_DISPATCH", None)
            .files(src(&ksw))
            .files(src(&["ksw2_dispatch"]))
            .compile("mpra_ksw2_sse41");
        base()
            .flag("-msse2")
            .flag("-mno-sse4.1")
            .define("KSW_CPU_DISPATCH", None)
            .define("KSW_SSE2_ONLY", None)
            .files(src(&ksw))
            .compile("mpra_ksw2_sse2");
    }
    println!("cargo:rustc-link-lib=m");
}
