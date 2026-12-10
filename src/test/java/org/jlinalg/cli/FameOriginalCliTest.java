/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.ByteArrayOutputStream;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import org.jlinalg.genetics.PlinkBedDataset;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class FameOriginalCliTest {
    @TempDir Path root;

    private List<String> panel() throws IOException {
        Path prefix=root.resolve("panel");
        var fam=new StringBuilder(); var trait=new StringBuilder("FID IID y\n");
        for(int i=1;i<=32;i++) { fam.append(i).append(" 1 0 0 0 -9\n"); trait.append(33-i).append(".0 1 ").append(i).append('\n'); }
        Files.writeString(Path.of(prefix+".fam"),fam);
        Files.writeString(Path.of(prefix+".bim"),"1 rsA 0 100 G T\n1 rsB 0 200 A C\n1 rsC 0 300 C T\n");
        byte[] bed=new byte[27]; bed[0]=0x6c; bed[1]=0x1b; bed[2]=1;
        Files.write(Path.of(prefix+".bed"),bed);
        Path y=Files.writeString(root.resolve("phen.txt"),trait);
        Path ann=Files.writeString(root.resolve("ann.txt"),"1 0\n0 1\n1 0\n");
        return List.of("--bfile",prefix.toString(),"--phenotypes",y.toString(),"--sample-key","fid","--variant","rsA",
                "--annotation",ann.toString(),"--jackknife-blocks","2","--binary",root.resolve("missing-exe").toString());
    }

    private int call(String name,List<String> base,String... more) {
        var args=new ArrayList<>(base); args.addAll(List.of(more));
        args.addAll(List.of("--out",root.resolve(name).toString()));
        try(var stream=new PrintStream(new ByteArrayOutputStream())) {
            return FameOriginalCli.run(args.toArray(String[]::new),stream,stream);
        }
    }

    @Test void actionableMissingRuntimeAfterValidatedReorderedFidInput() throws Exception {
        assertEquals(3,call("result",panel()));
        assertTrue(Files.readString(root.resolve("result/WARNINGS.md")).contains("runtime_install.py"));
        assertFalse(Files.exists(root.resolve("result/components.tsv")));
    }

    @Test void badBinAndInsufficientPartnerFailBeforeLaunch() throws Exception {
        var opts=panel();
        assertEquals(2,call("bad-bin",opts,"--gxg-bin","2"));
        Files.writeString(root.resolve("ann.txt"),"1 0\n0 1\n0 1\n");
        assertEquals(2,call("empty",opts));
        assertTrue(Files.readString(root.resolve("empty/WARNINGS.md")).contains("no partner"));
    }

    @Test void releaseSelectionAndFixedEffectRequireValidSettings() throws Exception {
        assertEquals(2,call("bad-release",List.of("--version","unverified")));
        assertEquals(2,call("missing-cov",panel(),"--fixed-focal","true"));
        assertTrue(Files.readString(root.resolve("missing-cov/WARNINGS.md")).contains("requires a covariate"));
    }

    @Test void userBinaryWithNoReceiptWarnsAndAConflictingReceiptStops() throws Exception {
        Path exe=Files.writeString(root.resolve("GENIE_GxG"),"test fixture");
        var notes=new ArrayList<String>(); var manifest=new java.util.LinkedHashMap<String,Object>();
        FameOriginalCli.verifyBinary(exe,"cfdd03f",manifest,notes);
        assertTrue(notes.get(0).contains("SOURCE UNVERIFIED")); assertFalse(manifest.containsKey("source_commit"));
        String digest=FollowupSupport.hash(exe);
        assertEquals(digest,manifest.get("executable_sha256"));
        Files.writeString(Path.of(exe+".source.tsv"),"mismatched release");
        assertThrows(VariantScoreAnalysis.Unavailable.class,()->FameOriginalCli.verifyBinary(exe,"cfdd03f",manifest,notes));
        String commit="cfdd03f241400ff9dc045370540204013d65fb99";
        Files.writeString(Path.of(exe+".source.tsv"),commit+"\t"+digest+"\n");
        FameOriginalCli.verifyBinary(exe,"cfdd03f",manifest,notes);
        assertEquals(commit,manifest.get("source_commit"));
    }

    @Test void retainsSignedEstimateAndOneBasedComponentContext() throws Exception {
        var variant=new PlinkBedDataset.Variant("2","rs11",93,"A","G",10);
        Path file=Files.writeString(root.resolve("source"),"sigma^2_0: 0.5 se: 0.2\nsigma^2_1: -0.01 se: 0.02\nsigma^2_2: 0.4 se: 0.11\n");
        FameOriginalCli.parse(file,root,variant,1);
        assertEquals("rs11\t11\t2\t93\tgxg\t-0.01\t0.02",Files.readAllLines(root.resolve("components.tsv")).get(2));
    }

    @Test void nonfiniteAndIncompleteUpstreamFitsCannotBeReportedAsSuccessful() throws Exception {
        var variant=new PlinkBedDataset.Variant("1","rs1",1,"C","T",0);
        Path file=Files.writeString(root.resolve("source"),"sigma^2_0: -nan se: nan\n");
        assertThrows(IOException.class,()->FameOriginalCli.parse(file,root,variant,1));
        Files.writeString(file,"sigma^2_0: 0.05 se: 0.1\n");
        assertThrows(IOException.class,()->FameOriginalCli.parse(file,root,variant,1));
    }
}
