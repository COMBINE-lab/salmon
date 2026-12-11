//! Test support: the option structs of one alignment/RAD quantification,
//! bundled so a test can set up "a run" in one place.
#![allow(dead_code)]

use std::path::{Path, PathBuf};

use salmon_align::{
    quantify_rad, write_alignment_rad, AlignQuantResult, AlignRadSummary, BamInput,
    InferenceOptions, QuantRun, RunInput,
};
use salmon_rad::ChunkCodec;

/// The three option structs a run is made of: how to quantify (`inf`), the
/// alignment file to read when there is one (`input`), and where the
/// quantification pass writes and what it was given (`run`).
#[derive(Clone)]
pub struct Opts {
    pub inf: InferenceOptions,
    pub input: BamInput,
    pub run: QuantRun,
}

impl Opts {
    /// A quantification of the RAD at `rad` as `salmon quant --rad` runs it,
    /// with library type `IU`.
    pub fn rad(rad: &Path, out: &Path) -> Self {
        Self {
            inf: InferenceOptions::new("IU"),
            input: BamInput::new(PathBuf::new()),
            run: QuantRun::new(
                RunInput::Rad {
                    rad: rad.to_path_buf(),
                    targets: None,
                },
                out.to_path_buf(),
            ),
        }
    }

    /// The alignment file `bam` converted to a RAD and quantified, the RAD
    /// being treated as a supplied one (so the metadata reports it as such);
    /// see [`Self::as_alignments`] for the `salmon quant -a` view. Library
    /// type `IU`.
    pub fn bam(bam: &Path, out: &Path) -> Self {
        Self {
            inf: InferenceOptions::new("IU"),
            input: BamInput::new(bam.to_path_buf()),
            run: QuantRun::new(
                RunInput::Rad {
                    rad: bam.to_path_buf(),
                    targets: None,
                },
                out.to_path_buf(),
            ),
        }
    }

    /// Describe the run as `salmon quant -a` does: alignments this run
    /// converted itself.
    pub fn as_alignments(&mut self) {
        self.run.input = RunInput::Alignments {
            alignments: self.input.bam.clone(),
            targets: self.input.transcripts.clone(),
        };
    }

    /// Set the `-t` transcriptome FASTA, for both passes.
    pub fn set_transcripts(&mut self, fasta: PathBuf) {
        self.input.transcripts = Some(fasta.clone());
        match &mut self.run.input {
            RunInput::Alignments { targets, .. } | RunInput::Rad { targets, .. } => {
                *targets = Some(fasta)
            }
            RunInput::Reads(_) => {}
        }
    }

    /// `write_alignment_rad` with these options, uncompressed.
    pub fn write_rad(&self, rad: &Path) -> anyhow::Result<AlignRadSummary> {
        write_alignment_rad(&self.input, &self.inf, rad, ChunkCodec::None)
    }

    /// `quantify_rad` with these options.
    pub fn quantify(&self, rad: &Path) -> anyhow::Result<AlignQuantResult> {
        quantify_rad(&self.inf, &self.run, rad)
    }
}
