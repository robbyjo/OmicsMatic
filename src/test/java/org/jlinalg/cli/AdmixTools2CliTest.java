/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import com.google.gson.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class AdmixTools2CliTest {
    @TempDir Path dir;

    @Test void genotypeOrPrecomputedInputAndMethodSpecificOptions() {
        assertThrows(IllegalArgumentException.class,()->AdmixTools2Cli.validate("f2-original",Map.of("f2-rds","x")));
        assertThrows(IllegalArgumentException.class,()->AdmixTools2Cli.validate("qpgraph-original",Map.of("geno-prefix","p","f2-dir","d","graph","g")));
        assertTrue(AdmixTools2Cli.options("find-graphs-original").containsAll(Set.of("numadmix","max-admix","replicates","admix-constraints","stop-gen")));
        assertFalse(AdmixTools2Cli.options("find-graphs-original").contains("numstart"));
        assertFalse(AdmixTools2Cli.options("qpwave-original").contains("target"));
        assertThrows(IllegalArgumentException.class,()->AdmixTools2Cli.validate("qpadm-original",Map.of("left","a","right","b","target","t","f2-rds","x","allsnps","true")));
        AdmixTools2Cli.validate("qpadm-original",Map.of("left","a","right","b","target","t","geno-prefix","x","allsnps","true"));
    }

    @Test void acceptsBalancedNumericalControlsAndRejectsInvalidSettingsBeforeR() {
        AdmixTools2Cli.validate("find-graphs-original",Map.of("f2-rds","b","stop-gen","100","numadmix","0","max-admix","3","stop-score","-1"));
        assertThrows(IllegalArgumentException.class,()->AdmixTools2Cli.validate("find-graphs-original",Map.of("f2-rds","x","numadmix","3","max-admix","2")));
        assertThrows(IllegalArgumentException.class,()->AdmixTools2Cli.validate("find-graphs-original",Map.of("f2-rds","x","init-graph","t","outpop","z")));
        assertThrows(IllegalArgumentException.class,()->AdmixTools2Cli.validate("f2-original",Map.of("geno-prefix","x","minmaf","0.3","maxmaf","0.2")));
        assertThrows(IllegalArgumentException.class,()->AdmixTools2Cli.validate("compare-graphs-original",Map.of("f2-rds","x","graph","a","graph2","b","nboot","1")));
        AdmixTools2Cli.validate("compare-graphs-original",Map.of("f2-dir","b","graph","a","graph2","c","nboot","250","score-type","test","lsqmode","2"));
    }

    @Test void inventoriesEveryExistingGenotypeSidecar() throws Exception {
        String prefix=dir.resolve("a b").toString();
        for(String ext:List.of(".geno",".snp",".ind"))Files.writeString(Path.of(prefix+ext),ext);
        var opts=AdmixTools2Inputs.resolve(Map.of("geno-prefix",prefix));
        Path stage=dir.resolve("unrelated-stage");
        var before=AdmixTools2Inputs.hashes(opts,stage);
        assertEquals(Set.of("geno-prefix.geno","geno-prefix.snp","geno-prefix.ind"),before.keySet());
        Files.writeString(Path.of(prefix+".snp"),"changed");
        assertNotEquals(before,AdmixTools2Inputs.hashes(opts,stage));
        Files.delete(Path.of(prefix+".ind"));
        assertThrows(NoSuchFileException.class,()->AdmixTools2Inputs.resolve(Map.of("geno-prefix",prefix)));
    }

    @Test void precomputedDirectoryFingerprintDetectsNestedChangesAndExcludesOwnOutput() throws Exception {
        Path d=Files.createDirectory(dir.resolve("blocked"));
        Path nested=Files.createDirectory(d.resolve("p")),stage=Files.createDirectory(d.resolve("stage"));
        var opts=AdmixTools2Inputs.resolve(Map.of("f2-dir",d.toString()));
        Files.writeString(nested.resolve("x.rds"),"one");var first=AdmixTools2Inputs.hashes(opts,stage);
        Files.writeString(stage.resolve("runtime.log"),"progress");assertEquals(first,AdmixTools2Inputs.hashes(opts,stage));
        Files.writeString(nested.resolve("x.rds"),"two");assertNotEquals(first,AdmixTools2Inputs.hashes(opts,stage));
    }

    @Test void rejectsZeroExitWorkerWithoutVerifiedRequiredScience() throws Exception {
        Path p=Files.createDirectory(dir.resolve("p"));JsonObject report=new JsonObject();
        report.addProperty("operation","qpadm-original");report.addProperty("source_commit",AdmixTools2Original.PIN);
        report.addProperty("package_version","2.0.0");JsonObject inventory=new JsonObject();report.add("products",inventory);
        assertThrows(IOException.class,()->AdmixTools2Original.verify("qpadm-original",report,p));
        for(String name:List.of("result.rds","weights.tsv","rankdrop.tsv")) {
            Path file=Files.writeString(p.resolve(name),name);JsonObject f=new JsonObject();
            f.addProperty("bytes",Files.size(file));f.addProperty("sha256",FollowupSupport.hash(file));inventory.add(name,f);
        }
        AdmixTools2Original.verify("qpadm-original",report,p);
        Files.writeString(p.resolve("weights.tsv"),"spoof");
        assertThrows(IOException.class,()->AdmixTools2Original.verify("qpadm-original",report,p));
    }

    @Test void missingRAndInvalidInputPublishOnlyActionableDiagnostics() throws Exception {
        Path f=Files.writeString(dir.resolve("input.rds"),"stub"), out=dir.resolve("run");
        try(var quiet=new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(3,AdmixTools2Cli.run(new String[]{"qpgraph-original","--f2-rds",f.toString(),"--graph",f.toString(),"--rscript",dir.resolve("absent").toString(),"--out",out.toString()},quiet,quiet));
            assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("SKIP3"));
            assertFalse(Files.exists(out.resolve("result.rds")));
            assertEquals(2,AdmixTools2Cli.run(new String[]{"f2-original","--f2-rds",f.toString(),"--out",dir.resolve("bad").toString()},quiet,quiet));
            assertEquals(2,AdmixTools2Cli.run(new String[]{"f2-original","--geno-prefix","missing","--out",out.toString()},quiet,quiet));
        }
    }
}
