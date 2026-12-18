/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;

/** Single-accession BAM inputs for P248. The caller supplies the sample label separately. */
final class CropSvInput {
    private CropSvInput() {}

    static void validate(Path bam, Path index, Path ref, Path fai) throws IOException {
        // Minimap2 can produce a BAM without RG or SM. Reject conflicting labels when present.
        PbsvInput.validateSingleSample(bam, index, ref, fai, null, false);
    }
}
