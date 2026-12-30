use std::fs;
use std::io::Write;
use std::path::Path;
use std::sync::{Arc, Mutex};

use kira_spliceqc::cli::config::{AnalysisMode, RunConfig, RunMode};
use kira_spliceqc::cli::run::run_pipeline;
use kira_spliceqc::expression::ExpressionMatrix;
use kira_spliceqc::expression::MmapExpressionMatrix;
use kira_spliceqc::input::detect::{detect_prefix, resolve_shared_cache_filename};
use tempfile::tempdir;

#[derive(Clone)]
struct BufferWriter {
    buffer: Arc<Mutex<Vec<u8>>>,
}

struct BufferGuard {
    buffer: Arc<Mutex<Vec<u8>>>,
}

impl<'a> tracing_subscriber::fmt::MakeWriter<'a> for BufferWriter {
    type Writer = BufferGuard;

    fn make_writer(&'a self) -> Self::Writer {
        BufferGuard {
            buffer: self.buffer.clone(),
        }
    }
}

impl Write for BufferGuard {
    fn write(&mut self, buf: &[u8]) -> std::io::Result<usize> {
        self.buffer.lock().unwrap().extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

fn write_tenx(dir: &Path) {
    let matrix = "%%MatrixMarket matrix coordinate integer general\n%\n5 2 5\n1 1 1\n2 1 1\n3 2 1\n4 2 1\n5 1 1\n";
    fs::write(dir.join("matrix.mtx"), matrix).unwrap();

    let features = "g1\tSNRPC\ng2\tSF3A1\ng3\tSF3B1\ng4\tSRSF1\ng5\tHNRNPA1\n";
    fs::write(dir.join("features.tsv"), features).unwrap();

    let barcodes = "cell1\ncell2\n";
    fs::write(dir.join("barcodes.tsv"), barcodes).unwrap();
}

fn write_prefixed_tenx(dir: &Path, prefix: &str) {
    let matrix = "%%MatrixMarket matrix coordinate integer general\n%\n5 2 5\n1 1 1\n2 1 1\n3 2 1\n4 2 1\n5 1 1\n";
    fs::write(dir.join(format!("{prefix}_matrix.mtx")), matrix).unwrap();

    let features = "g1\tSNRPC\ng2\tSF3A1\ng3\tSF3B1\ng4\tSRSF1\ng5\tHNRNPA1\n";
    fs::write(dir.join(format!("{prefix}_features.tsv")), features).unwrap();

    let barcodes = "cell1\ncell2\n";
    fs::write(dir.join(format!("{prefix}_barcodes.tsv")), barcodes).unwrap();
}

fn write_valid_cache(path: &Path) {
    let genes = ["SNRPC", "SF3A1", "SF3B1", "SRSF1", "HNRNPA1"].map(str::to_owned);
    let barcodes = ["cell1", "cell2"].map(str::to_owned);
    let types = genes.each_ref().map(|_| String::from("Gene Expression"));
    kira_shared_sc_cache::write_shared_cache(
        path,
        &kira_shared_sc_cache::SharedCacheWriteInput {
            genes: &genes,
            barcodes: &barcodes,
            col_ptr: &[0, 3, 5],
            row_idx: &[0, 1, 4, 2, 3],
            values_u32: &[1; 5],
            feature_types: Some(&types),
            ..Default::default()
        },
    )
    .unwrap();
}

#[test]
fn prefix_detection_prefixed_and_non_prefixed() {
    let plain = tempdir().unwrap();
    write_tenx(plain.path());
    assert_eq!(detect_prefix(plain.path()).unwrap(), None);

    let prefixed = tempdir().unwrap();
    write_prefixed_tenx(prefixed.path(), "XYZ");
    assert_eq!(
        detect_prefix(prefixed.path()).unwrap(),
        Some("XYZ".to_string())
    );
}

#[test]
fn shared_cache_filename_resolution() {
    assert_eq!(resolve_shared_cache_filename(None), "kira-organelle.bin");
    assert_eq!(
        resolve_shared_cache_filename(Some("XYZ")),
        "XYZ.kira-organelle.bin"
    );
}

#[test]
fn shared_cache_read_mmap_validation_and_traversal() {
    let temp = tempdir().unwrap();
    let cache_path = temp.path().join("kira-organelle.bin");
    write_valid_cache(&cache_path);

    let cache = kira_shared_sc_cache::read_shared_cache_snapshot(&cache_path).unwrap();
    assert_eq!(cache.n_genes(), 5);
    assert_eq!(cache.n_cells(), 2);
    assert_eq!(cache.nnz(), 5);
    assert_eq!(
        cache.genes().to_vec(),
        vec![
            "SNRPC".to_string(),
            "SF3A1".to_string(),
            "SF3B1".to_string(),
            "SRSF1".to_string(),
            "HNRNPA1".to_string()
        ]
    );
    assert_eq!(
        cache.barcodes().to_vec(),
        vec!["cell1".to_string(), "cell2".to_string()]
    );
    assert_eq!(cache.col_ptr(), &[0u64, 3, 5][..]);
    assert_eq!(cache.row_idx(), &[0u32, 1, 4, 2, 3][..]);
    assert_eq!(cache.values_u32(), &[1u32, 1, 1, 1, 1][..]);

    let matrix = MmapExpressionMatrix::open_shared_cache(&cache_path).unwrap();
    assert_eq!(matrix.n_genes(), 5);
    assert_eq!(matrix.n_cells(), 2);
    assert_eq!(matrix.gene_symbol(0), "SNRPC");
    assert_eq!(matrix.gene_id(0), "");
    assert_eq!(matrix.libsize(0), 3);
    assert_eq!(matrix.cell_name(1), "cell2");
    assert_eq!(matrix.count(0, 0), 1);
    assert_eq!(matrix.count(3, 1), 1);
    assert_eq!(matrix.count(2, 0), 0);
}

#[test]
fn shared_cache_crc_tamper_is_rejected() {
    let temp = tempdir().unwrap();
    let cache_path = temp.path().join("kira-organelle.bin");
    write_valid_cache(&cache_path);

    let mut bytes = fs::read(&cache_path).unwrap();
    bytes[16] ^= 0x01;
    fs::write(&cache_path, bytes).unwrap();

    // Both the low-level mmap and the MmapExpressionMatrix wrapper should reject.
    let err = MmapExpressionMatrix::open_shared_cache(&cache_path).unwrap_err();
    let msg = err.to_string().to_lowercase();
    assert!(
        msg.contains("crc") || msg.contains("invalid shared cache"),
        "got: {}",
        err
    );
}

#[test]
fn pipeline_mode_uses_cache_when_present() {
    let input = tempdir().unwrap();
    let cache_path = input.path().join("kira-organelle.bin");
    write_valid_cache(&cache_path);

    let out = tempdir().unwrap();
    let config = RunConfig {
        input: input.path().to_path_buf(),
        out_dir: out.path().to_path_buf(),
        cache_path: None,
        layers: None,
        junctions: None,
        metadata: None,
        stratify_by: None,
        reference: None,
        catalog: None,
        min_counts: 0,
        min_genes: 0,
        mode: AnalysisMode::Cell,
        run_mode: RunMode::Pipeline,
        output_json: true,
        output_tsv: false,
        extended: false,
        threads: None,
        experimental_signatures: false,
    };

    run_pipeline(config).unwrap();
    assert!(
        out.path()
            .join("kira-spliceqc")
            .join("spliceqc.tsv")
            .exists()
    );
    assert!(
        out.path()
            .join("kira-spliceqc")
            .join("summary.json")
            .exists()
    );
    assert!(
        out.path()
            .join("kira-spliceqc")
            .join("pipeline_step.json")
            .exists()
    );
}

#[test]
fn pipeline_mode_missing_cache_falls_back_with_warn() {
    let input = tempdir().unwrap();
    write_prefixed_tenx(input.path(), "XYZ");
    let expected_cache = input.path().join("XYZ.kira-organelle.bin");

    let out = tempdir().unwrap();
    let config = RunConfig {
        input: input.path().to_path_buf(),
        out_dir: out.path().to_path_buf(),
        cache_path: None,
        layers: None,
        junctions: None,
        metadata: None,
        stratify_by: None,
        reference: None,
        catalog: None,
        min_counts: 0,
        min_genes: 0,
        mode: AnalysisMode::Cell,
        run_mode: RunMode::Pipeline,
        output_json: true,
        output_tsv: false,
        extended: false,
        threads: None,
        experimental_signatures: false,
    };

    let buffer = Arc::new(Mutex::new(Vec::new()));
    let writer = BufferWriter {
        buffer: buffer.clone(),
    };
    let subscriber = tracing_subscriber::fmt()
        .with_writer(writer)
        .with_ansi(false)
        .with_env_filter(tracing_subscriber::EnvFilter::new("warn"))
        .finish();
    let dispatch = tracing::Dispatch::new(subscriber);
    tracing::dispatcher::with_default(&dispatch, || {
        run_pipeline(config).unwrap();
    });

    let logs = String::from_utf8(buffer.lock().unwrap().clone()).unwrap();
    assert_eq!(
        logs.matches("shared cache not found in pipeline mode")
            .count(),
        1
    );
    assert!(logs.contains(&expected_cache.display().to_string()));
}

#[test]
fn pipeline_mode_invalid_cache_is_hard_error() {
    let input = tempdir().unwrap();
    write_tenx(input.path());
    fs::write(input.path().join("kira-organelle.bin"), b"corrupt").unwrap();

    let out = tempdir().unwrap();
    let config = RunConfig {
        input: input.path().to_path_buf(),
        out_dir: out.path().to_path_buf(),
        cache_path: None,
        layers: None,
        junctions: None,
        metadata: None,
        stratify_by: None,
        reference: None,
        catalog: None,
        min_counts: 0,
        min_genes: 0,
        mode: AnalysisMode::Cell,
        run_mode: RunMode::Pipeline,
        output_json: true,
        output_tsv: false,
        extended: false,
        threads: None,
        experimental_signatures: false,
    };

    let err = run_pipeline(config).unwrap_err();
    assert!(err.to_string().contains("invalid shared cache"));
}

#[test]
fn cache_reads_feature_ids_and_requires_unmixed_rna() {
    use kira_shared_sc_cache::{SharedCacheWriteInput, write_shared_cache};
    let temp = tempdir().unwrap();
    let file = temp.path().join("kira-organelle.bin");
    let genes = ["shared".into(), "shared".into()];
    let ids = ["ENSG00002".into(), "ENSG00001".into()];
    let barcodes = ["A".into(), "B".into()];
    for second_type in [Some("Gene Expression"), Some("Antibody Capture"), None] {
        let feature_types = second_type.map(|kind| ["Gene Expression".to_owned(), kind.to_owned()]);
        write_shared_cache(
            &file,
            &SharedCacheWriteInput {
                genes: &genes,
                feature_ids: Some(&ids),
                feature_types: feature_types.as_ref().map(|labels| labels.as_slice()),
                barcodes: &barcodes,
                col_ptr: &[0, 2, 3],
                row_idx: &[0, 1, 1],
                values_u32: &[2, 7, 5],
                ..Default::default()
            },
        )
        .unwrap();
        let opened = MmapExpressionMatrix::open_shared_cache(&file);
        if second_type == Some("Gene Expression") {
            let matrix = opened.unwrap();
            assert_eq!(matrix.gene_id(0), "ENSG00002");
            assert_eq!(matrix.gene_id(1), "ENSG00001");
            assert_eq!(matrix.count(1, 1), 5);
            assert_eq!(matrix.libsize(0), 9);
            assert_eq!(matrix.libsize(1), 5);
        } else {
            let expected = if second_type.is_none() {
                "requires explicit Gene Expression feature types"
            } else {
                "select the RNA modality"
            };
            assert!(opened.unwrap_err().to_string().contains(expected));
        }
    }
}
