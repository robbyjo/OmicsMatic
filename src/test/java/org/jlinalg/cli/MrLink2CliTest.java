/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MrLink2CliTest {
    @TempDir Path dir;

    private static final String HEADER = "rsid\tchromosome\tbase_pair_location\teffect_allele\tother_allele\tbeta\tstandard_error\tp_value\tn\n";
    private static final String EXPOSURE = HEADER + "rs1\t1\t1000000\tA\tG\t0.3\t0.01\t1e-20\t250\n"
            + "rs2\t1\t1000160\tC\tT\t-0.03\t0.01\t0.003\t250\n";
    private static final String OUTCOME = HEADER + "rs2\t1\t1000160\tT\tC\t0.02\t0.01\t0.04\t300\n"
            + "rs1\t1\t1000000\tG\tA\t0.01\t0.01\t0.31\t300\n";
    private static final String BIM = "1 rs1 0 1000000 A G\n1 rs2 0 1000160 C T\n";
    private static final String REGION = "1:750000-1250000";
    private static final String RESULT_HEADER = "region\tvar_explained\tm_snps_overlap\talpha\tse(alpha)\tp(alpha)"
            + "\tsigma_y\tse(sigma_y)\tp(sigma_y)\tsigma_x\tfunction_time\texposure_file\toutcome_file\n";
    private static final String RESULT = REGION + "\t0.99\t2\t-0.12\t0.02\t0.00002\t0.003\t0.001\t0.002\t0.02\t1\tx.tsv\ty.tsv\n";
    private static final String LOG = "We have 2 snps in the " + REGION + " region\n"
            + "{'optim_alpha_h0_success': True, 'optim_sigma_y_h0_success': True, 'optim_ha_success': True}\n";

    private void prepare() throws IOException {
        Files.writeString(dir.resolve("x"), EXPOSURE);
        Files.writeString(dir.resolve("y"), OUTCOME);
        Files.writeString(dir.resolve("r.fam"), "f a 0 0 0 -9\nf b 0 0 0 -9\nf c 0 0 0 -9\nf d 0 0 0 -9\nf e 0 0 0 -9\n");
        Files.writeString(dir.resolve("r.bim"), BIM);
        Files.write(dir.resolve("r.bed"), new byte[]{108, 27, 1, (byte)184, 3, 35, 0});
    }

    private void expect(String run, int expected, String message, String... extra) throws IOException {
        Path result = dir.resolve(run);
        var args = new ArrayList<>(List.of("fit", "--exposure", dir.resolve("x").toString(), "--outcome", dir.resolve("y").toString(),
                "--reference-bed", dir.resolve("r").toString(), "--center", "1000000", "--chromosome", "1", "--out", result.toString()));
        args.addAll(List.of(extra));
        var buffer = new ByteArrayOutputStream();
        try (var log = new PrintStream(buffer)) {
            assertEquals(expected, MrLink2Cli.run(args.toArray(String[]::new), log, log), buffer.toString());
        }
        assertTrue(buffer.toString().contains(message), buffer.toString());
        String warning = Files.readString(result.resolve("WARNINGS.md"));
        assertTrue(warning.contains(expected == 3 ? "SKIP3" : "FAIL2"));
        assertTrue(Files.readString(result.resolve("analysis-status.json")).contains("\"exit_code\":" + expected));
        for (String file : List.of("results.tsv", "work", "panel.tsv", "x.tsv", "y.tsv"))
            assertFalse(Files.exists(result.resolve(file)));
    }

    @Test void acceptsReorderedAndSwappedRowsThenRequiresPinnedRuntime() throws Exception {
        prepare();
        expect("absent", 3, "Supply --script");
        var script = Files.writeString(dir.resolve("untrusted.py"), "print('wrong version')");
        expect("wrong", 2, "SHA-256", "--script", script.toString());
        Files.delete(dir.resolve("r.bed"));
        expect("missing", 3, "r.bed");
    }

    @Test void checksBothAllelesAssemblyAndRowIdentityBeforeLaunch() throws Exception {
        prepare();
        Path y = dir.resolve("y");
        Files.writeString(y, OUTCOME.replace("\tG\tA", "\tC\tA"));
        expect("mismatch", 2, "allele mismatch");
        Files.writeString(y, OUTCOME.replace("\tG\tA", "\tT\tA"));
        expect("strand", 2, "non-palindromic");
        Files.writeString(y, OUTCOME.replace("1000160", "1000161"));
        expect("assembly", 2, "coordinate");
        Files.writeString(y, OUTCOME.replace("rs2", "rs1"));
        expect("dupe", 2, "unique rsIDs");
        Files.writeString(y, OUTCOME.replace("rs2", "rs3"));
        expect("different", 2, "same rsIDs");
    }

    @Test void intervalSampleSizeLeadAndFiniteStatistics() throws Exception {
        prepare();
        Path x = dir.resolve("x");
        Files.writeString(x, EXPOSURE.replace("1000160", "1250001"));
        expect("outside", 2, "Restrict summaries");
        Files.writeString(x, EXPOSURE.replace("1e-20", "5e-8"));
        expect("boundary", 2, "exposure P");
        Files.writeString(x, EXPOSURE.replace("1e-20\t250", "1e-20\t230"));
        expect("sample", 2, "95%");
        Files.writeString(x, EXPOSURE.replace("0.3", "NaN"));
        expect("nan", 2, "decimal beta");
        Files.writeString(x, EXPOSURE.replace("0.01", "0.0"));
        expect("zero", 2, "standard error");
        Files.writeString(x, EXPOSURE.replace("0.003", "1.1"));
        expect("invalidP", 2, "between zero and one");
    }

    @Test void checksGenotypeEncodingLengthMissingnessAndMaf() throws Exception {
        prepare();
        Path bed = dir.resolve("r.bed");
        Files.write(bed, new byte[]{108, 27, 0, (byte)184, 3, 35, 0});
        expect("major", 2, "SNP-major");
        Files.write(bed, new byte[]{108, 27, 1, (byte)184, 3, 35});
        expect("truncated", 2, "Truncated BED");
        Files.write(bed, new byte[]{108, 27, 1, (byte)185, 3, 35, 0});
        expect("missing", 2, "complete genotypes");
        Files.write(bed, new byte[]{108, 27, 1, 0, 0, 35, 0});
        expect("fixed", 2, "MAF");
    }

    @Test void zeroExitCannotHideNoEstimateOrInvalidInference() throws Exception {
        var log = Files.writeString(dir.resolve("upstream.log"), LOG);
        assertThrows(IOException.class, () -> MrLink2Cli.verify(dir, REGION, 3));
        var data = Files.writeString(dir.resolve("results.tsv"), RESULT_HEADER + RESULT);
        assertEquals(2, MrLink2Cli.verify(dir, REGION, 3));
        for (String bad : List.of("", RESULT + RESULT, RESULT.replace("0.99", "0.97"), RESULT.replace("-0.12", "NaN"),
                RESULT.replace("0.02", "-0.02"), RESULT.replace("0.002", "2"), RESULT.replace("y.tsv", "z.tsv"),
                RESULT.replace(REGION, "2:750000-1250000"), RESULT.replace("\t2\t", "\t4\t"))) {
            Files.writeString(data, RESULT_HEADER + bad);
            assertThrows(IOException.class, () -> MrLink2Cli.verify(dir, REGION, 3), bad);
        }
        Files.writeString(data, RESULT_HEADER + RESULT);
        Files.writeString(log, LOG.replace("ha_success': True", "ha_success': False"));
        assertThrows(IOException.class, () -> MrLink2Cli.verify(dir, REGION, 3));
        Files.writeString(log, LOG);
        Files.writeString(dir.resolve("results.tsv_no_estimate"), "NO_SNPS_IN_LD_MATRIX\n");
        assertThrows(IOException.class, () -> MrLink2Cli.verify(dir, REGION, 3));
    }
}
