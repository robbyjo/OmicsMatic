/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.*;
import static org.junit.jupiter.api.Assertions.*;

class Shapeit4JointInputTest {
    @TempDir Path tmp;
    private Path cohort(String file,String id,String rows) throws Exception {
        Path p=tmp.resolve(file);
        Files.writeString(p,"##fileformat=VCFv4.2\n##contig=<ID=22>\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"+id+"\n"+rows);
        return p;
    }
    private String row(int pos,String alt,String fmt,String call) {
        return "22\t"+pos+"\t.\tA\t"+alt+"\t.\tPASS\t.\t"+fmt+"\t"+call+"\n";
    }
    private void setup(String second,String a,String b) throws Exception {
        cohort("a.vcf","X",a);cohort("b.vcf",second,b);
        Files.writeString(tmp.resolve("list.tsv"),"cohort\tvcf\nfirst\ta.vcf\nsecond\tb.vcf\n");
    }
    private Path join(String mode) throws Exception {
        Path out=Files.createDirectory(tmp.resolve(mode));
        Shapeit4JointInput.run(Map.of("cohorts",tmp.resolve("list.tsv").toString(),"region","22:10-40",
                "build","hg38","sites",mode),out,new HashMap<>(),new ArrayList<>());
        return out;
    }
    @Test void unionAndIntersectionRespectAllelesSamplesPhaseAndBounds() throws Exception {
        setup("Y",row(9,"T","GT","1/1")+row(10,"T","DP:GT","4:1|0")+row(20,"G","GT","1/1")
                +row(30,"G","GT","1/0")+row(40,"C","GT","0/."),
                row(10,"T","GT","0|0")+row(30,"C","GT","0/1")+row(40,"C","GT","1|1"));
        Path u=join("union"),i=join("intersection");
        assertTrue(Files.isRegularFile(u.resolve("joint.vcf.gz.csi")));
        try(var f=FollowupSupport.textReader(u.resolve("joint.vcf.gz"))) {
            var rows=f.lines().filter(l->!l.startsWith("#")).toList();
            assertEquals(3,rows.size());
            assertTrue(rows.get(0).endsWith("\t0/1\t0/0"));assertTrue(rows.get(1).endsWith("\t1/1\t./."));
            assertTrue(rows.get(2).endsWith("\t./.\t1/1"));
        }
        assertTrue(Files.readString(i.resolve("positions.tsv")).contains("20\t1\tabsent_from_cohort"));
        assertTrue(Files.readString(i.resolve("positions.tsv")).contains("30\t2\tordered_allele_mismatch"));
    }
    @Test void duplicatePositionIsExcludedInAllCohorts() throws Exception {
        setup("Y",row(10,"T","GT","0|0")+row(20,"G","GT","0/1")+row(20,"G","GT","0/1"),
                row(10,"T","GT","1/0")+row(20,"G","GT","1/1"));
        assertTrue(Files.readString(join("union").resolve("positions.tsv")).contains("20\t2\tduplicate_position"));
    }
    @Test void refusesSharedSampleIdentityAndHaploidCalledGT() throws Exception {
        setup("X",row(10,"T","GT","0/1"),row(10,"T","GT","1/1"));
        assertThrows(java.io.IOException.class,()->join("union"));
        setup("Y",row(10,"T","GT","1"),row(10,"T","GT","0/0"));
        assertThrows(java.io.IOException.class,()->join("intersection"));
    }
}
