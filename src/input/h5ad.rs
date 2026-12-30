use std::path::Path;

use kira_scio::api::{Reader, ReaderOptions};
use kira_scio::detect::DetectedFormat;

use crate::input::error::InputError;
use crate::input::{GeneSymbolSource, H5ADInput};

#[derive(Debug, Clone, PartialEq, Eq)]
pub struct H5ADValidation {
    pub input: H5ADInput,
    pub n_genes: usize,
    pub n_cells: usize,
    pub has_multiple_samples: bool,
    pub has_metadata: bool,
}

pub fn validate(path: &Path) -> Result<H5ADValidation, InputError> {
    // Cheap metadata-only probe; stage 1 will do the full read once.
    let reader = Reader::with_options(
        path,
        ReaderOptions {
            force_format: Some(DetectedFormat::H5ad),
            ..ReaderOptions::default()
        },
    );
    let (n_cells, n_genes) = reader
        .read_shape()
        .map_err(|e| InputError::UnsupportedInput(e.message))?;
    check_dims(n_genes, n_cells)?;

    let file = hdf5::File::open(path).map_err(|e| InputError::UnsupportedInput(e.to_string()))?;
    let x_is_csr = match file.group("X") {
        Ok(group) => sparse_is_csr(&group)?,
        Err(_) => false,
    };
    let gene_symbol_source = if [
        "gene_symbols",
        "feature_name",
        "gene_symbol",
        "gene_name",
        "symbol",
    ]
    .iter()
    .any(|name| file.link_exists(&format!("var/{name}")))
    {
        GeneSymbolSource::VarGeneSymbols
    } else {
        GeneSymbolSource::VarNamesFallback
    };
    Ok(H5ADValidation {
        input: H5ADInput {
            path: path.to_path_buf(),
            x_is_csr,
            gene_symbol_source,
        },
        n_genes,
        n_cells,
        has_multiple_samples: false,
        has_metadata: true,
    })
}

fn check_dims(n_genes: usize, n_cells: usize) -> Result<(), InputError> {
    if n_genes == 0 || n_cells == 0 {
        return Err(InputError::InvalidMatrixDimensions);
    }
    if n_genes > u32::MAX as usize || n_cells > u32::MAX as usize {
        return Err(InputError::DimensionTooLarge { n_genes, n_cells });
    }
    Ok(())
}

fn sparse_is_csr(group: &hdf5::Group) -> Result<bool, InputError> {
    use hdf5::types::{FixedAscii, FixedUnicode, TypeDescriptor, VarLenAscii, VarLenUnicode};

    let attrs = group
        .attr_names()
        .map_err(|e| InputError::UnsupportedInput(e.to_string()))?;
    let Some(key) = ["encoding-type", "h5sparse_format"]
        .into_iter()
        .find(|key| attrs.iter().any(|a| a == key))
    else {
        // SCIO interprets legacy sparse groups without an encoding as CSR.
        return Ok(true);
    };
    let attr = group
        .attr(key)
        .map_err(|_| InputError::UnsupportedH5ADLayout)?;
    let dtype = attr
        .dtype()
        .and_then(|dt| dt.to_descriptor())
        .map_err(|_| InputError::UnsupportedH5ADLayout)?;
    let value = match dtype {
        TypeDescriptor::VarLenUnicode => attr.read_scalar::<VarLenUnicode>().map(|v| v.to_string()),
        TypeDescriptor::VarLenAscii => attr.read_scalar::<VarLenAscii>().map(|v| v.to_string()),
        TypeDescriptor::FixedAscii(n) if n <= 512 => {
            attr.read_scalar::<FixedAscii<512>>().map(|v| v.to_string())
        }
        TypeDescriptor::FixedUnicode(n) if n <= 512 => attr
            .read_scalar::<FixedUnicode<512>>()
            .map(|v| v.to_string()),
        _ => return Err(InputError::UnsupportedH5ADLayout),
    }
    .map_err(|_| InputError::UnsupportedH5ADLayout)?;
    match value.as_str() {
        "csr_matrix" | "csr" => Ok(true),
        "csc_matrix" | "csc" => Ok(false),
        _ => Err(InputError::UnsupportedH5ADLayout),
    }
}
