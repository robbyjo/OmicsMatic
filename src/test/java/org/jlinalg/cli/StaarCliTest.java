/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.io.IOException;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.HashMap;
import java.util.Map;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class StaarCliTest {
    @TempDir Path dir;
    private int run(String... args) {
        var sink=new PrintStream(new ByteArrayOutputStream());
        return StaarCli.run(args,sink,sink);
    }
    private Path file(String name,String value) throws Exception {
        Path f=dir.resolve(name);Files.createDirectories(f.getParent());return Files.writeString(f,value);
    }
    @Test void helpIncludesOriginalAndNativeOperations() {
        var text=new ByteArrayOutputStream();var sink=new PrintStream(text);
        assertEquals(0,StaarCli.run(new String[]{"--help"},sink,sink));
        for (String name:new String[]{"original","score-test","correct-masks","combine-components"})
            assertTrue(text.toString().contains("staar "+name));
    }
    @Test void absentInputProducesSkipAndProtectsExistingDestination() throws Exception {
        Path out=dir.resolve("skipped");
        String[] args={"original","--genotypes",dir.resolve("absent").toString(),"--samples","missing","--sets","missing","--out",out.toString()};
        assertEquals(3,run(args));String note=Files.readString(out.resolve("WARNINGS.md"));
        assertTrue(note.contains("SKIP3"));assertFalse(Files.exists(out.resolve("components.tsv")));
        assertEquals(2,run(args));assertEquals(note,Files.readString(out.resolve("WARNINGS.md")));
    }
    @Test void missingRscriptAndInvalidFamilyHaveDifferentStatus() throws Exception {
        String f=file("data.tsv","unit input\n").toString();
        Path a=dir.resolve("missing-r");
        assertEquals(3,run("original","--genotypes",f,"--samples",f,"--sets",f,"--rscript",dir.resolve("missing-exe").toString(),"--out",a.toString()));
        assertTrue(Files.readString(a.resolve("WARNINGS.md")).contains("--rscript"));
        Path b=dir.resolve("bad-family");
        assertEquals(2,run("original","--genotypes",f,"--samples",f,"--sets",f,"--family","poisson","--out",b.toString()));
        assertTrue(Files.readString(b.resolve("WARNINGS.md")).contains("gaussian or binomial"));
    }
    @Test void paperProfileLimitsAndInvalidMafAreExplicit() throws Exception {
        String f="unused";Path a=dir.resolve("kin"),b=dir.resolve("maf");
        assertEquals(2,run("original","--genotypes",f,"--samples",f,"--sets",f,"--profile","p154","--kinship",f,"--out",a.toString()));
        assertTrue(Files.readString(a.resolve("WARNINGS.md")).contains("unrelated"));
        assertEquals(2,run("original","--genotypes",f,"--samples",f,"--sets",f,"--rare-maf","0.7","--out",b.toString()));
        assertTrue(Files.readString(b.resolve("WARNINGS.md")).contains("(0,0.5]"));
    }
    @Test void originalAdmissionRequiresSixCompleteBlocksAndUniqueGeneMasks() throws Exception {
        for (String f:new String[]{"original/null.rds","original/sets.rds","model.txt","eligible-variants.tsv","runtime-versions.txt"})
            file(f,"boundary unit fixture");
        String header="gene\tmask\tpval\tEAC\tACAT_O\tnum_variant\tcMAC\tstatus\treason\n";
        String row="G\tmissense\t0.1\t13\t0.12\t3\t13\ttested\t\n";
        file("set-tests.tsv",header+row+"H\tmissense\tNA\t1\tNA\tNA\tNA\tskipped\tEAC below 10\n");
        var s=new StringBuilder("gene\tmask\ttest\tbeta_weight\tannotation\trole\tsource_label\tpvalue\n");
        for (String m:new String[]{"SKAT","Burden","ACAT-V"}) for (String w:new String[]{"1,25","1,1"})
            for (String role:new String[]{"baseline","combined"}) s.append("G\tmissense\t"+m+"\t"+w+"\t\t"+role+"\t"+m+"("+w+")\t0.22\n");
        String all=s.toString();file("components.tsv",all);
        var detail=new HashMap<String,Object>();StaarOriginal.check(dir,Map.of(),detail);assertEquals(1,detail.get("tested_sets"));
        file("components.tsv",all.substring(0,all.lastIndexOf("G\tmissense")));
        assertThrows(IOException.class,()->StaarOriginal.check(dir,Map.of(),detail));
        file("components.tsv",all);file("set-tests.tsv",header+row+row);
        assertThrows(IOException.class,()->StaarOriginal.check(dir,Map.of(),detail));
    }
}
