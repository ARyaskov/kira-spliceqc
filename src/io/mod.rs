use std::path::Path;

use kira_scio::api::{Reader, ReaderOptions};
use kira_scio::detect::DetectedFormat;

use crate::input::error::InputError;

#[derive(Debug, Clone)]
pub struct RawMatrix {
    pub genes: Vec<String>,
    /// Gene identifiers (Ensembl ids when the input has them; may equal the symbols).
    pub gene_ids: Vec<String>,
    pub cells: Vec<String>,
    pub triplets: Vec<(u32, u32, u32)>,
}

pub mod h5ad;
pub mod junctions;
pub mod layers;
pub mod mtx;

pub(crate) mod auxiliary;

/// Read exact, unsigned counts without a floating-point intermediate.
pub(crate) fn read_via_scio(path: &Path, format: DetectedFormat) -> Result<RawMatrix, InputError> {
    let canonical = Reader::with_options(
        path,
        ReaderOptions {
            force_format: Some(format),
            ..ReaderOptions::default()
        },
    )
    .read_typed::<u32>()
    .map_err(|e| InputError::UnsupportedInput(e.message))?;
    if canonical
        .metadata
        .feature_types
        .as_ref()
        .is_some_and(|types| {
            types
                .iter()
                .any(|kind| !kind.eq_ignore_ascii_case("Gene Expression"))
        })
    {
        return Err(InputError::UnsupportedInput(
            "select Gene Expression features before splicing QC".into(),
        ));
    }
    Ok(RawMatrix {
        genes: canonical.metadata.gene_symbols,
        gene_ids: canonical.metadata.gene_ids,
        cells: canonical.metadata.barcodes,
        triplets: triplets(&canonical.matrix)?,
    })
}

fn triplets(matrix: &kira_scio::SoaCscMatrix<u32>) -> Result<Vec<(u32, u32, u32)>, InputError> {
    let mut entries = Vec::with_capacity(matrix.values().len());
    for (cell, window) in matrix.col_ptr().windows(2).enumerate() {
        let cell = u32::try_from(cell).map_err(|_| InputError::CellIndexOverflow)?;
        for i in window[0] as usize..window[1] as usize {
            entries.push((matrix.row_idx()[i], cell, matrix.values()[i]));
        }
    }
    Ok(entries)
}
