/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.LinkedHashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AllelicSeriesCliTest {
    @TempDir Path tmp;
    private int run(String... args) {
        var stream = new PrintStream(new ByteArrayOutputStream());
        return AllelicSeriesCli.run(args,stream,stream);
    }
    private Path put(String name,String data) throws Exception {
        Path path=tmp.resolve(name);
        Files.createDirectories(path.getParent());
        return Files.writeString(path,data);
    }
    @Test void completeFiniteOmnibusMayExcludeAnUnavailableComponent() throws Exception {
        put("runtime-versions.txt","AllelicSeries 0.1.1.2\nR reference\n");
        put("original/fit.rds","stand-in for admission unit test");
        put("betas.tsv","test\tbeta\tse\nbase\t0.5\t0.25\nsum\t0.4\t0.22\n");
        Path p=put("pvalues.tsv","test\ttype\tpval\nbaseline\tburden\t0.02\nsum_count\tburden\t0.03\nallelic_skat\tskat\tNA\nomni\tomni\t0.021\n");
        var notes=new ArrayList<String>();
        var details=new LinkedHashMap<String,Object>();
        AllelicSeriesOriginalResults.check("original-summary",Map.of(),tmp,details,notes);
        assertEquals("0.1.1.2",details.get("original_release"));
        assertTrue(notes.stream().anyMatch(n -> n.contains("allelic_skat")));
        for (String bad : new String[]{"-0.02","1.2","NA"}) {
            Files.writeString(p,Files.readString(p).replaceFirst("omni\\tomni\\t[^\\n]+","omni\tomni\t"+bad));
            assertThrows(IOException.class,()->AllelicSeriesOriginalResults.check("original-summary",Map.of(),tmp,details,notes));
        }
    }
    @Test void summaryProductsMustHaveMatchingVariantOrderAndCorrelationDimensions() throws Exception {
        put("runtime-versions.txt","AllelicSeries 0.1.1.5\n");
        put("original/sumstats.rds","unit test shape only");
        put("sumstats.tsv","id\tanno\tbeta\tse\tmaf\tp\nv1\t1\t-0.12\t0.05\t0.01\t0.017\nv2\t2\t0.1\t0.02\t0.025\t0.003\n");
        String correct="id\tv1\tv2\nv1\t1\t-0.12\nv2\t-0.12\t1\n";
        Path ld=put("ld.tsv",correct);
        var details=new LinkedHashMap<String,Object>();
        AllelicSeriesOriginalResults.check("original-sumstats",Map.of(),tmp,details,new ArrayList<>());
        assertEquals(2,details.get("summary_variants"));
        for (String bad : new String[]{correct.replace("id\tv1\tv2","id\tv2\tv1"),
                correct.replace("v1\t1\t-0.12","v1\t0.8\t-0.12"),correct.replace("v2\t-0.12\t1\n","")}) {
            Files.writeString(ld,bad);
            assertThrows(IOException.class,()->AllelicSeriesOriginalResults.check("original-sumstats",Map.of(),tmp,details,new ArrayList<>()));
        }
    }
    @Test void sourceReleaseAndRequestedOutputsAreMandatory() throws Exception {
        put("runtime-versions.txt","AllelicSeries 0.0.1\n");
        var details=new LinkedHashMap<String,Object>();
        var notes=new ArrayList<String>();
        assertThrows(IOException.class,()->AllelicSeriesOriginalResults.check("original-genotype",Map.of(),tmp,details,notes));
        put("runtime-versions.txt","AllelicSeries 0.1.1.5\n");
        put("pvalues.tsv","test\ttype\tpval\nomni\tomni\t0.4\n");
        assertThrows(IOException.class,()->AllelicSeriesOriginalResults.check("original-genotype",Map.of("omni-only","true"),tmp,details,notes));
        put("original/fit.rds","unit-test scalar");
        AllelicSeriesOriginalResults.check("original-genotype",Map.of("omni-only","true"),tmp,details,notes);
        assertThrows(IOException.class,()->AllelicSeriesOriginalResults.check("original-genotype",Map.of(),tmp,details,notes));
    }
    @Test void absentRuntimeOrInputProducesClearSkipAndNoScientificProduct() throws Exception {
        Path input=put("input.tsv","id\tanno\tbeta\tse\nsnp1\t1\t0.1\t0.2\n");
        Path absent=tmp.resolve("no-Rscript");
        Path dest=tmp.resolve("skipped");
        assertEquals(3,run("original-summary","--input",input.toString(),"--rscript",absent.toString(),"--out",dest.toString()));
        assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("SKIP3"));
        assertFalse(Files.exists(dest.resolve("pvalues.tsv")));
        assertEquals(3,run("original-summary","--input",tmp.resolve("absent").toString(),"--out",tmp.resolve("missing").toString()));
    }
    @Test void invalidFlagsFailAndPreexistingBundleIsPreserved() throws Exception {
        Path dest=tmp.resolve("failed");
        assertEquals(2,run("original-genotype","--binary","maybe","--out",dest.toString()));
        String w=Files.readString(dest.resolve("WARNINGS.md"));
        assertTrue(w.contains("true or false"));
        assertEquals(2,run("original-genotype","--out",dest.toString()));
        assertEquals(w,Files.readString(dest.resolve("WARNINGS.md")));
    }
    @Test void helpNamesAllThreeOriginalOperationsAndTheNativeEntryPoint() {
        var buf=new ByteArrayOutputStream();
        var stream=new PrintStream(buf);
        assertEquals(0,AllelicSeriesCli.run(new String[]{"--help"},stream,stream));
        for (String name : new String[]{"summary","original-summary","original-genotype","original-sumstats"})
            assertTrue(buf.toString().contains("allelic-series "+name));
    }
}
