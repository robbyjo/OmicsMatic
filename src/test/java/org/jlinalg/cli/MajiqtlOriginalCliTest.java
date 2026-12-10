/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class MajiqtlOriginalCliTest {
    @TempDir Path dir;
    int invoke(String op,String folder,String... flags) throws Exception {
        Path vcf=dir.resolve("geno.gz"),bed=dir.resolve("pheno.gz");
        for (Path file:List.of(vcf,bed)) {
            Files.writeString(file,"fixture");
            Files.writeString(Path.of(file+".tbi"),"index fixture");
        }
        var args=new ArrayList<>(List.of("--vcf",vcf.toString(),"--bed",bed.toString(),"--out",dir.resolve(folder).toString()));
        args.addAll(List.of(flags));
        try(var s=new PrintStream(new ByteArrayOutputStream())) {
            return MajiqtlOriginalCli.run(op,args.toArray(String[]::new),s,s);
        }
    }
    @Test void missingPersonalSource() throws Exception {
        assertEquals(3,invoke("associate-original","empty","--mode","psi","--source-dir",dir.resolve("absent").toString()));
        assertTrue(Files.readString(dir.resolve("empty/WARNINGS.md")).contains("runtime_install.py"));
        assertFalse(Files.exists(dir.resolve("empty/associations.tsv")));
        assertEquals("fixture",Files.readString(dir.resolve("geno.gz")));
    }
    @Test void validatesCountAndWindow() throws Exception {
        assertEquals(2,invoke("associate-original","missing","--mode","count"));
        assertEquals(2,invoke("associate-original","bad","--mode","psi","--window-pos","arbitrary"));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("total-bed"));
    }
    @Test void validatesSeedAndShardOptions() throws Exception {
        assertEquals(2,invoke("sgene-original","seed","--association-prefix","shard","--threads","2","--seed","9"));
        assertTrue(Files.readString(dir.resolve("seed/WARNINGS.md")).contains("one worker"));
        assertEquals(2,invoke("sgene-original","inputs","--association-prefix","shard","--association-dir","dir"));
    }
    @Test void missingInterpreter() throws Exception {
        assertEquals(3,invoke("associate-original","missing-python","--mode","psi","--source-dir",dir.toString(),
                "--python",dir.resolve("no-such-python").toString()));
        assertTrue(Files.readString(dir.resolve("missing-python/WARNINGS.md")).contains("Could not start Python"));
        assertFalse(Files.exists(dir.resolve("missing-python/associations.tsv")));
    }
    @Test void validatesWeightedParent() throws Exception {
        Path parent=Files.createDirectory(dir.resolve("run"));
        Path settings=parent.resolve("settings.tsv");
        String rows="key\tvalue\nmode\tpsi\nworkers\t1\nwindow_bp\t100000\nwindow_pos\tgene\n";
        String[] flags={"--association-dir",parent.toString(),"--source-dir",dir.resolve("absent").toString()};
        Files.writeString(settings,rows.replace("psi","count"));
        assertEquals(2,invoke("sgene-original","count-parent",flags));
        assertTrue(Files.readString(dir.resolve("count-parent/WARNINGS.md")).contains("fit status"));
        Files.writeString(settings,rows.replace("100000","1000"));
        assertEquals(2,invoke("sgene-original","window-parent",flags));
        Files.writeString(settings,rows);
        Files.writeString(parent.resolve("manifest.yaml"),"vcf_sha256: incorrect\n");
        assertEquals(2,invoke("sgene-original","identity-parent",flags));
        Files.writeString(parent.resolve("manifest.yaml"),"vcf_sha256: "+FollowupSupport.hash(dir.resolve("geno.gz"))+"\n");
        assertEquals(3,invoke("sgene-original","correct-parent",flags));
    }
}
