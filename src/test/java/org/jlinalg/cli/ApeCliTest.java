/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.ByteArrayOutputStream;
import java.io.PrintStream;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.List;
import org.jlinalg.phylogeny.NewickTree;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ApeCliTest {
    @TempDir Path dir;
    private final ByteArrayOutputStream messages=new ByteArrayOutputStream();
    private int run(String... a) {try(var s=new PrintStream(messages)) {return ApeCli.run(a,s,s);}}
    private Path file(String name,String data) throws Exception {
        return Files.writeString(dir.resolve(name),data);
    }
    @Test void fullHelpCoversEightOperations() {
        assertEquals(0,run("--help"));
        for(String op:List.of("pcoa","moran","root","patristic")) {
            assertTrue(messages.toString().contains("ape "+op+" "));
            assertTrue(messages.toString().contains("ape "+op+"-original "));
        }
    }
    @Test void signedPatristicPathsExcludeTheRootStem() throws Exception {
        Path tree=file("tree.nwk","((A:2,B:-1):3,C:5):55;");
        Path out=dir.resolve("out");
        assertEquals(0,run("patristic","--tree",tree.toString(),"--out",out.toString()));
        assertEquals(List.of("id\tA\tB\tC","A\t0.0\t1.0\t10.0","B\t1.0\t0.0\t7.0","C\t10.0\t7.0\t0.0"),Files.readAllLines(out.resolve("distances.tsv")));
    }
    @Test void rootingPreservesBranchLengthsAndBothCladeResolutions() throws Exception {
        Path tree=file("tree.nwk","((A:1,B:2)AB:3,(C:4,(D:5,E:6)DE:7)CDE:8)old;");
        NewickTree original=NewickTree.parse(Files.readString(tree));
        for(boolean resolve:List.of(false,true)) for(boolean single:List.of(false,true)) {
            String key=resolve+"-"+single;
            Path ids=file(key+".txt",single?"D\n":"D\nE\n"),out=dir.resolve("o"+key);
            assertEquals(0,run("root","--tree",tree.toString(),"--outgroup",ids.toString(),"--resolve-root",String.valueOf(resolve),"--out",out.toString()),messages.toString());
            NewickTree x=NewickTree.parse(Files.readString(out.resolve("rooted.nwk")));
            assertEquals(resolve?2:3,x.nodes().get(0).children().size());
            assertEquals(resolve?"Root":"DE",x.nodes().get(0).label());
            assertEquals(original.taxa(),x.taxa());
            for(String a:original.taxa()) for(String b:original.taxa()) assertEquals(original.distance(a,b),x.distance(a,b));
        }
    }
    @Test void oldRootStemIsKeptOnlyWhenResolvingAnAlreadyBasalSingleton() throws Exception {
        Path tree=file("stem.nwk","(A:1,B:2,(C:3,D:4):5):77;");
        for(String taxon:List.of("A","C")) {
            Path group=file(taxon+".txt",taxon+"\n"), out=dir.resolve("out"+taxon);
            assertEquals(0,run("root","--tree",tree.toString(),"--outgroup",group.toString(),"--resolve-root","true","--out",out.toString()));
            var result=NewickTree.parse(Files.readString(out.resolve("rooted.nwk")));
            assertEquals(taxon.equals("A")?Double.valueOf(77):null,result.nodes().get(0).branchLength());
            assertEquals(7,result.distance("C","D"));
        }
    }
    @Test void rejectsMixedOutgroupAndIncompleteMetric() throws Exception {
        Path tree=file("tree","((A:1,B):1,(C:1,D:1):1);"), bad=file("outgroup","A\nC\n");
        assertEquals(3,run("patristic","--tree",tree.toString(),"--out",dir.resolve("no-length").toString()));
        Files.writeString(tree,"((A:1,B:1):1,(C:1,D:1):1);");
        assertEquals(2,run("root","--tree",tree.toString(),"--outgroup",bad.toString(),"--out",dir.resolve("mixed").toString()));
    }
    @Test void skippingOriginalProducesUserAction() throws Exception {
        Path d=file("dist","id\tA\tB\nA\t0\t1\nB\t1\t0\n"),out=dir.resolve("missing");
        assertEquals(3,run("pcoa-original","--distance",d.toString(),"--rscript",dir.resolve("absent").toString(),"--out",out.toString()));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("--rscript"));
        assertFalse(Files.exists(out.resolve("result.rds")));
    }
    @Test void rejectsUnknownEditionBeforeLaunchingR() {
        assertEquals(2,run("patristic-original","--runtime-version","5.8-1","--tree","absent","--out",dir.resolve("edition").toString()));
    }
    @Test void nativeRootRetainsQuotedLabelsAndLengthlessTopology() throws Exception {
        Path tree=file("quoted","(('a b',B),(C,(D,E)));"), list=file("ids","a b\n"), out=dir.resolve("rooted");
        assertEquals(0,run("root","--tree",tree.toString(),"--outgroup",list.toString(),"--resolve-root","true","--out",out.toString()));
        var t=NewickTree.parse(Files.readString(out.resolve("rooted.nwk")));
        assertTrue(t.taxa().contains("a b"));
        assertTrue(t.nodes().stream().noneMatch(n->n.branchLength()!=null));
    }
}
