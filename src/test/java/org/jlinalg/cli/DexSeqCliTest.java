/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class DexSeqCliTest {
    @TempDir Path dir;
    private int run(String... args) {
        var sink=new PrintStream(new ByteArrayOutputStream());
        return DexSeqCli.run(args,sink,sink);
    }
    private Path put(String name,String text) throws Exception {
        Path p=dir.resolve(name);
        Files.createDirectories(p.getParent());
        return Files.writeString(p,text);
    }
    @Test void helpIncludesOriginalAndNativeEntryPoints() {
        var text=new ByteArrayOutputStream();
        var out=new PrintStream(text);
        assertEquals(0,DexSeqCli.run(new String[]{"--help"},out,out));
        for (String s:new String[]{"original","prepare-counts","usage","per-gene-qvalue","switches"})
            assertTrue(text.toString().contains("dexseq "+s));
    }
    @Test void missingInputCreatesActionableSkipAndProtectsExistingOutput() throws Exception {
        Path dst=dir.resolve("out");
        String[] args={"original","--reference","a","--test","b","--samples",dir.resolve("absent").toString(),
                "--counts",dir.resolve("absent").toString(),"--out",dst.toString()};
        assertEquals(3,run(args));
        String w=Files.readString(dst.resolve("WARNINGS.md"));
        assertTrue(w.contains("SKIP3"));
        assertTrue(w.contains("Restore"));
        assertFalse(Files.exists(dst.resolve("results.tsv")));
        assertEquals(2,run(args));
        assertEquals(w,Files.readString(dst.resolve("WARNINGS.md")));
    }
    @Test void missingRuntimeIsReportedSeparatelyFromInvalidModel() throws Exception {
        Path c=put("counts.tsv","gene_id\tfeature_id\ta\tb\ng\tE1\t1\t2\n");
        Path m=put("samples.tsv","sample_id\tcondition\na\ta\nb\tb\n");
        Path dst=dir.resolve("missing-r");
        assertEquals(3,run("original","--counts",c.toString(),"--samples",m.toString(),"--reference","a",
                "--test","b","--rscript",dir.resolve("no-r").toString(),"--out",dst.toString()));
        assertTrue(Files.readString(dst.resolve("WARNINGS.md")).contains("--rscript"));
        Path failed=dir.resolve("failed");
        assertEquals(2,run("original","--counts",c.toString(),"--samples",m.toString(),"--reference","a",
                "--test","a","--out",failed.toString()));
        assertTrue(Files.readString(failed.resolve("WARNINGS.md")).contains("distinct"));
    }
    @Test void exonReferenceMustNameAnOriginalFactorLevel() throws Exception {
        Path dst=dir.resolve("bad-reference");
        assertEquals(2,run("original","--reference","a","--test","b","--counts","unneeded","--samples","unneeded",
                "--exon-reference","invalid","--out",dst.toString()));
        assertTrue(Files.readString(dst.resolve("WARNINGS.md")).contains("must be this or others"));
    }
    @Test void incompatibleAbundanceOptionsFailBeforeR() throws Exception {
        Path dst=dir.resolve("both");
        assertEquals(2,run("original","--reference","a","--test","b","--counts","unneeded","--samples","unneeded",
                "--abundance","a","--fractions","b","--out",dst.toString()));
        assertTrue(Files.readString(dst.resolve("WARNINGS.md")).contains("Select one"));
    }
    @Test void originalAdmissionRequiresIdentifiableTestedFeaturesAndRequestedUsage() throws Exception {
        for (String f:new String[]{"original/fit.rds","original/results.rds","per-gene.tsv","id-map.tsv","size-factors.tsv",
                "runtime-versions.txt","model.txt"}) put(f,"unit-test input");
        String header="groupID\tfeatureID\texonBaseMean\tdispersion\tstat\tpvalue\tpadj\n";
        String row="g\tE1\t1\t0.2\t4.3\t0.04\t0.08\n";
        String excluded="g\tE2\t0\tNA\tNA\tNA\tNA\n";
        var info=new HashMap<String,Object>();
        put("results.tsv",header+row+excluded);
        DexSeqOriginal.check(dir,Map.of(),info);
        assertEquals(2,info.get("features"));
        assertEquals(1,info.get("tested_features"));
        assertThrows(IOException.class,()->DexSeqOriginal.check(dir,Map.of("fractions","x"),info));
        for (String bad:new String[]{row+row,excluded,row.replace("0.04","1.4"),row.replace("0.08","-1")}) {
            put("results.tsv",header+bad);
            assertThrows(IOException.class,()->DexSeqOriginal.check(dir,Map.of(),info));
        }
    }
}
