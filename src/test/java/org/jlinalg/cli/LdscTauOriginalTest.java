/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.junit.jupiter.api.BeforeEach;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

import static org.junit.jupiter.api.Assertions.*;

class LdscTauOriginalTest {
    @TempDir Path dir;
    private final LdscTauOriginal reader = new LdscTauOriginal();
    private static final String H2 = "Total Observed scale h2: 0.1234 (0.0123)\n";
    private static final String RESULTS = "Category Enrichment Enrichment_std_error Enrichment_p Coefficient\n"
            + "PeakL2_0 1.5 0.25 3e-4 2e-7\nbaseL2_1 1 0 NA -8e-8\n";
    private static final String BLOCK = " 1.2e-7\t-3.2e-9\n";

    private Path write(String name, String body) throws IOException {
        Path path = dir.resolve(name);
        if (name.endsWith(".gz")) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(path))) {
                out.write(body.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(path, body);
        return path;
    }

    private static String annotation(int chr) {
        boolean flip = chr % 2 == 0;
        String header = (flip ? "CHR SNP BP" : "CHR BP SNP") + " CM Peak\n";
        int[] offsets = flip ? new int[]{0, 2} : new int[]{0, 1, 2};
        var data = new StringBuilder(header);
        for (int x : offsets) {
            String site = "rs" + chr + "_" + x;
            String bp = Integer.toString(x + 10);
            data.append(chr).append('\t').append(flip ? site + " " + bp : bp + " " + site)
                    .append(" 0 ").append(chr*10 + x).append('\n');
        }
        return data.toString();
    }

    @BeforeEach void prepare() throws IOException {
        write("run.log","Total Liability scale h2: 0.25 (0.05)\n" + H2);
        write("run.results",RESULTS);
        write("run.part_delete",BLOCK.repeat(199) + "-5.2e-6 9\n");
        for (int chr = 1; chr <= 22; chr++) {
            write("a." + chr + (chr % 2 == 0 ? ".annot.gz" : ".annot"), annotation(chr));
            write("m." + chr + ".l2.M_5_50",chr % 2 == 0 ? "1.0\n" : "2\n");
        }
    }

    private LdscTauOriginal.Data read(String column) throws IOException {
        return reader.read(dir.resolve("run"), column, dir.resolve("a.@").toString(), dir.resolve("m.@").toString());
    }

    @Test void withinAutosomeCenteringAndFullUnfilteredDenominator() throws IOException {
        var d = read("PeakL2_0");
        // Within-CHR sums of squares are 2 for every chromosome, despite different means and sizes.
        assertEquals(Math.sqrt(44.0/33), d.sd(), 1e-13);
        assertEquals(55, d.rows());
        assertEquals(33, d.reference());
        assertEquals(.1234, d.h2());
        assertEquals(200, d.deletes().length);
        assertEquals(1.2e-7, d.deletes()[0]);
        assertEquals(-5.2e-6, d.deletes()[199]);
        assertEquals(1.5, d.enrichment());
        assertEquals(.25, d.enrichmentSe());
        assertEquals(3e-4, d.enrichmentP());
        var meta = new LinkedHashMap<String,Object>();
        reader.verify(meta);
        var hashes = (Map<?,?>)meta.get("reference_sha256");
        assertEquals(47, hashes.size());
        assertEquals(FollowupSupport.hash(dir.resolve("a.2.annot.gz")), hashes.get(dir.resolve("a.2.annot.gz").toString()));
        assertFalse(meta.containsKey("generic_ldsc_column_warning"));
    }

    @Test void optionalMissingEnrichmentAndGenericColumnWarning() throws IOException {
        write("run.results",RESULTS.replace("PeakL2_0 1.5 0.25 3e-4", "L2_0 NA NA NA"));
        var d = read("L2_0");
        assertNull(d.enrichment());
        assertNull(d.enrichmentSe());
        assertNull(d.enrichmentP());
        var meta = new LinkedHashMap<String,Object>();
        reader.verify(meta);
        assertTrue(meta.containsKey("generic_ldsc_column_warning"));
    }

    @Test void checkCachedPanelIdentityAndContent() throws IOException {
        read("PeakL2_0");
        write("other.results",RESULTS.replace("PeakL2_0", "OtherL2_0"));
        write("other.log",H2);
        write("other.part_delete",BLOCK.repeat(200));
        assertThrows(IOException.class, () -> reader.read(dir.resolve("other"), "OtherL2_0",
                dir.resolve("a.@").toString(), dir.resolve("m.@").toString()));
        var p = dir.resolve("a.1.annot");
        var time = Files.getLastModifiedTime(p);
        write("a.1.annot",annotation(1).replace(" 0 12\n"," 0 13\n"));
        Files.setLastModifiedTime(p,time);
        assertThrows(IOException.class, () -> reader.verify(new HashMap<>()));
    }

    private void reject(String name, String body) throws IOException {
        write(name, body);
        IOException error = assertThrows(IOException.class, () -> read("PeakL2_0"), name);
        assertFalse(LdscH2Batch.missing(error), name);
    }

    @Test void requireExactlyOnePositiveObservedLogEstimate() throws IOException {
        for (String log : List.of(H2 + H2, H2.replace("Observed","Liability"), H2.replace("0.1234","0"),
                H2.replace("0.1234","-1"), H2.replace("0.0123","NA"), H2.replace("0.1234","NaN")))
            reject("run.log",log);
    }

    @Test void requireFirstTargetAndConsistentDeleteDimensions() throws IOException {
        for (String body : List.of(RESULTS.replace("PeakL2_0","ElseL2_0"), RESULTS.replace("baseL2_1","PeakL2_0"),
                RESULTS.replace("3e-4","1.2"), RESULTS.replace("0.25","NaN"), RESULTS.replace("Enrichment_p","p")))
            reject("run.results",body);
        write("run.results",RESULTS);
        for (String body : List.of(BLOCK.repeat(199), BLOCK.repeat(201), "1\n".repeat(200),
                BLOCK.repeat(199) + "1 NA\n", BLOCK.repeat(199) + "NaN 1\n"))
            reject("run.part_delete",body);
    }

    @Test void rejectInconsistentAutosomesDuplicateSnpAndDegenerateSd() throws IOException {
        for (String body : List.of(annotation(3).replace("Peak", "Other"), annotation(3).replace("rs3_1", "rs1_0"),
                annotation(3).replace("3\t10", "4\t10"), annotation(3).replace(" 0 30", " 0 NA"),
                annotation(3).replace("CM Peak", "CM Peak Extra")))
            reject("a.3.annot", body);
        for (int i=1; i<=22; i++)
            write("a."+i+(i%2 == 0 ? ".annot.gz" : ".annot"),annotation(i).replaceAll(" 0 [0-9]+\n"," 0 "+i+"\n"));
        assertThrows(IOException.class, () -> read("PeakL2_0"));
    }

    @Test void validateCommonReferenceCounts() throws IOException {
        for (String n : List.of("0\n", "-1\n", "1.5\n", "1 1\n", "NA\n", "2\n1\n", "4\n"))
            reject("m.1.l2.M_5_50",n);
    }

    @Test void absentRequiredFileIsUnavailable() throws IOException {
        Files.delete(dir.resolve("m.12.l2.M_5_50"));
        IOException ex = assertThrows(IOException.class, () -> read("PeakL2_0"));
        assertTrue(LdscH2Batch.missing(ex));
    }
}
