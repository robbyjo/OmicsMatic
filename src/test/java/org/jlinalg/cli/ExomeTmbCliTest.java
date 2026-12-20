/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class ExomeTmbCliTest {
    @TempDir Path tmp;
    private static final String HEAD = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";
    private static final String SITE = "1\t1\t.\tA\tG\t.\tPASS\t.\n";
    private static final String MULTI = "1\t2\t.\tT\tC,TT,G\t.\tPASS\tAS_FilterStatus=SITE|weak_evidence|SITE\n";
    private static final String[] RECORD = {"--bases","500000","--unit","record"};
    private static final String[] ALLELE = {"--bases","500000","--unit","allele"};

    private Path run(String data, int code, String... options) throws IOException {
        Path parent = Files.createTempDirectory(tmp, "case");
        Path file = parent.resolve("sample calls.vcf");
        if (data != null) Files.writeString(file, data);
        Path dest = parent.resolve("result");
        var argv = new ArrayList<>(List.of("exome-tmb","--no-log","--no-config",
                "--input",file.toString(),"--out",dest.toString()));
        argv.addAll(List.of(options));
        var bytes = new ByteArrayOutputStream();
        try (var out = new PrintStream(bytes)) {
            assertEquals(code,JLinAlgCli.run(argv.toArray(String[]::new),out,out),bytes::toString);
        }
        assertFalse(bytes.toString().contains("private-id"));
        String note = Files.readString(dest.resolve("WARNINGS.md"));
        assertFalse(note.contains("private-id"));
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":" + code));
        if (code != 0) {
            assertFalse(Files.exists(dest.resolve("records.tsv")));
            assertFalse(Files.exists(dest.resolve("summary.tsv")));
            assertTrue(note.contains(code == 3 ? "SKIP3" : "FAIL2"));
        }
        return dest;
    }

    @Test void separatesAllelesFromSitesAndKeepsIndels() throws IOException {
        for (String[] options : List.of(RECORD, ALLELE)) {
            Path result = run(HEAD + SITE + MULTI, 0, options);
            assertEquals(3, Files.readAllLines(result.resolve("records.tsv")).size());
            String numbers = options == RECORD ? "2\t500000\t4.000000000000" : "3\t500000\t6.000000000000";
            assertTrue(Files.readString(result.resolve("summary.tsv")).contains("\t2\t2\t0\t3\t" + numbers + "\tNA"));
            assertTrue(Files.readString(result.resolve("WARNINGS.md")).contains("MULTIALLELIC"));
        }
    }

    @Test void bedIsDenominatorAndChecksAnchors() throws IOException {
        Path bed = Files.writeString(tmp.resolve("capture.bed"),"1\t1\t3\n1\t2\t4\n");
        var d = run(HEAD + SITE + MULTI, 0, "--targets", bed.toString(), "--unit", "record");
        assertTrue(Files.readString(d.resolve("summary.tsv")).contains("\t2\t3\t666666.666666666667\t1"));
        assertTrue(Files.readString(d.resolve("WARNINGS.md")).contains("CHECK TARGETS"));
        assertTrue(Files.readString(d.resolve("manifest.yaml")).contains(FollowupSupport.hash(bed)));
    }

    @Test void explicitlyMissingAlleleStatus() throws IOException {
        String vcf = HEAD + MULTI.replace("SITE|weak_evidence|SITE", ".");
        run(vcf, 2, ALLELE);
        Path d = run(vcf, 0, RECORD);
        assertTrue(Files.readString(d.resolve("summary.tsv")).contains("\tNA\t1\t500000\t"));
    }

    @Test void zeroAndEmptyAreDistinct() throws IOException {
        Path a = run(HEAD, 0, RECORD);
        assertFalse(Files.exists(a.resolve("summary.tsv")));
        assertTrue(Files.readString(a.resolve("WARNINGS.md")).contains("NO_RESULT"));
        Path b = run(HEAD + SITE.replace("PASS", "strand_bias"), 0, ALLELE);
        assertTrue(Files.readString(b.resolve("summary.tsv")).contains("\t0.000000000000\t"));
    }

    @Test void invalidInputsLeaveNoPartialTables() throws IOException {
        for (String bad : List.of("PASS;weak_evidence",".","0","weak_evidence;"))
            run(HEAD + SITE + MULTI.replace("PASS",bad), 2, RECORD);
        for (String value : List.of("SITE","SITE||SITE","SITE,other|SITE|SITE","x|y|z","SITE|SITE|SITE;AS_FilterStatus=SITE"))
            run(HEAD + MULTI.replace("SITE|weak_evidence|SITE",value), 2, RECORD);
        for (String text : List.of(SITE + SITE, MULTI + SITE,
                SITE.replace("A\tG","A\t<DEL>"), SITE.replace("\t1\t","\tprivate-id\t"),
                SITE.replace("\tG\t","\tG,g\t"), SITE + SITE.replace("1\t1", "2\t1") + MULTI))
            run(HEAD + text, 2, RECORD);
    }

    @Test void requiresUnitAndExactlyOneValidDenominator() throws IOException {
        run(HEAD + SITE, 2, "--bases","100");
        run(HEAD + SITE, 2, "--unit","record");
        run(HEAD + SITE, 2, "--bases","1","--targets","missing","--unit","record");
        for (String value : List.of("0","1.5","9223372036854775808"))
            run(HEAD + SITE, 2, "--bases",value,"--unit","allele");
        run(null, 3, RECORD);
        run(HEAD + SITE, 3, "--unit","record","--targets",tmp.resolve("absent").toString());
    }

    @Test void samplePayloadIsNeverExported() throws IOException {
        String data = HEAD.stripTrailing() + "\tFORMAT\tprivate-id\n" + SITE.stripTrailing() + "\tGT\t0/1\n";
        Path d = run(data, 0, RECORD);
        String rows = Files.readString(d.resolve("records.tsv"));
        assertFalse(rows.contains("private-id"));
        assertFalse(rows.contains("0/1"));
    }
}
