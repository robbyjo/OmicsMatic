/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class DeepVariantOriginalTest {
    @TempDir Path directory;

    private void diagnostic(String version, String model, int expected, String action, String... region) throws Exception {
        Path out = directory.resolve("result");
        var args = new java.util.ArrayList<>(List.of("call-original","--out",out.toString(),"--expected-version",version,
                "--model",model,"--reference",directory.resolve("missing.fa").toString(),"--reads",directory.resolve("reads.bam").toString()));
        args.addAll(List.of(region));
        var log = new ByteArrayOutputStream();
        assertEquals(expected, DeepVariantCli.run(args.toArray(String[]::new),new PrintStream(log),new PrintStream(log)));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains(action),log.toString());
        assertTrue(Files.readString(out.resolve("analysis-status.json")).contains("\"exit_code\":"+expected));
        assertFalse(Files.exists(out.resolve("calls.vcf.gz")));
    }

    @Test void missingReferenceIdentifiesPrerequisite() throws Exception {
        diagnostic("1.4.0","WES",3,"FASTA");
    }
    @Test void unverifiedVersionIdentifiesSupportedVersions() throws Exception {
        diagnostic("1.3.0","WGS",2,"1.4.0");
    }
    @Test void unsupportedModelListsAssays() throws Exception {
        diagnostic("1.5.0","unspecified",2,"PACBIO");
    }
    @Test void ambiguousRegionSelectionHasAction() throws Exception {
        diagnostic("1.5.0","PACBIO",2,"Supply one","--region","chr20:11-30","--regions-bed","targets.bed");
    }
}
