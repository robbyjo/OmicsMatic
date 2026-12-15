/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Collections;
import java.util.HashMap;
import java.util.List;
import java.util.Map;
import java.util.zip.GZIPOutputStream;
import java.util.stream.IntStream;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class TopmedImputationAuditTest {
    @TempDir Path temp;

    private Path vcf(int n, List<String> records, boolean gzip) throws IOException {
        String samples = String.join("\t", IntStream.range(0,n).mapToObj(i -> "s"+i).toList());
        String text = "##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t"
                + samples + "\n" + String.join("\n",records) + "\n";
        Path p = Files.createTempFile(temp, "panel-", gzip ? ".vcf.gz" : ".vcf");
        if (gzip) {
            try (var out = new GZIPOutputStream(Files.newOutputStream(p))) {
                out.write(text.getBytes(StandardCharsets.UTF_8));
            }
        } else Files.writeString(p,text);
        return p;
    }

    private String site(int pos, String info, String format, List<String> values) {
        return "22\t"+pos+"\tdb\tA\tG\t.\tPASS\t"+info+"\t"+format+"\t"+String.join("\t",values);
    }

    private Path run(Path p, String source) throws IOException {
        Path out = Files.createTempDirectory(temp,"out-");
        TopmedImputationAudit.run(Map.of("vcf", p.toString(), "maf-source",source), out,
                new HashMap<>(),new ArrayList<>());
        return out;
    }

    private List<Map<String,String>> rows(Path d, String name) throws IOException {
        var lines=Files.readAllLines(d.resolve(name+".tsv"));
        String[] header=lines.get(0).split("\t",-1);
        List<Map<String,String>> result=new ArrayList<>();
        for (String line:lines.subList(1,lines.size())) {
            String[] fields=line.split("\t",-1);
            assertEquals(header.length,fields.length);
            Map<String,String> row=new HashMap<>();
            for (int i=0;i<fields.length;i++) row.put(header[i],fields[i]);
            result.add(row);
        }
        return result;
    }

    @Test void decimalThresholdsAndAlleleDenominators() throws IOException {
        List<String> low=new ArrayList<>(Collections.nCopies(50,"0/0:0.02"));
        low.set(0,"0/1:0.02"); // one ALT / 100 called chromosomes by both estimators
        Path input=vcf(50,List.of(site(1,"R2=0.8;AF=.01;MAF=.01","GT:DS",low),
            site(2,"R2=.80000000000000001;AF=.9899999999999999;MAF=.5","GT:DS",
                    Collections.nCopies(50,"1/1:1.98"))),false);
        var dosage=rows(run(input,"dosage"),"variants");
        assertEquals("FAIL",dosage.get(0).get("r022_r2_gt_0_8"));
        assertEquals("FAIL",dosage.get(0).get("r022_maf_gt_0_01"));
        assertEquals("PASS",dosage.get(0).get("r015_gt_maf_ge_0_01"));
        assertEquals("PASS",dosage.get(1).get("r022_r2_gt_0_8"));
        assertEquals("FAIL",dosage.get(1).get("r022_maf_gt_0_01"));
        assertEquals(0.01,Double.parseDouble(dosage.get(1).get("ds_maf")),0.0);
        assertEquals("PASS",rows(run(input,"info-af"),"variants").get(1).get("r022_site"));
        assertEquals("PASS",rows(run(input,"info"),"variants").get(1).get("r022_site"));
        assertEquals("FAIL",rows(run(input,"gt"),"variants").get(1).get("r022_site"));
    }

    @Test void preservesIndependentMissingGenotypesDosagesAndQualityFields() throws IOException {
        Path input=vcf(4,List.of(
            site(1,"R2=.95","GT:DS",List.of("0/0:.","1|1:1.75","0/.:.25","./.:.")),
            site(2,"RSQ=.99;ER2=.99","DS",List.of(".5","1",".","2")),
            site(3,".","GT",List.of("0/1","./.","0|0","1|0"))),true);
        Path output=run(input,"dosage");
        var sites=rows(output,"variants");
        assertEquals("2",sites.get(0).get("gt_called"));
        assertEquals("2",sites.get(0).get("gt_missing"));
        assertEquals("2",sites.get(0).get("ds_called"));
        assertEquals(1.0/3,Double.parseDouble(sites.get(0).get("hwe_p")),1e-15);
        assertEquals(.5,Double.parseDouble(sites.get(0).get("ds_maf")),0.0);
        assertEquals("PASS",sites.get(0).get("r022_site"));
        assertEquals("FAIL",sites.get(0).get("r015_site_metrics"));
        assertEquals("UNASSESSED",sites.get(1).get("r022_r2_gt_0_8"));
        assertEquals("NA",sites.get(1).get("gt_called"));
        assertEquals("NA",sites.get(2).get("ds_called"));
        var samples=rows(output,"samples");
        assertEquals("2",samples.get(0).get("gt_sites"));
        assertEquals("2",samples.get(0).get("ds_sites"));
        assertEquals("1",samples.get(0).get("ds_missing"));
        assertTrue(samples.stream().allMatch(r->r.get("r015_gt_missing_le_0_02").equals("UNASSESSED")));
    }

    @Test void inclusiveSiteAndSampleMissingnessBoundaries() throws IOException {
        var records=new ArrayList<String>();
        for (int k=0;k<50;k++) {
            var values=new ArrayList<>(Collections.nCopies(20,"0/1"));
            if (k==0) values.set(0,"./.");
            if (k<2) values.set(1,".");
            records.add(site(k+1,".","GT",values));
        }
        Path out=run(vcf(20,records,false),"gt");
        var sites=rows(out,"variants");
        assertEquals("FAIL",sites.get(0).get("r015_gt_missing_le_0_05"));
        assertEquals("PASS",sites.get(1).get("r015_gt_missing_le_0_05"));
        var samples=rows(out,"samples");
        assertEquals("PASS",samples.get(0).get("r015_gt_missing_le_0_02"));
        assertEquals("FAIL",samples.get(1).get("r015_gt_missing_le_0_02"));
    }

    @Test void distinguishesExactHweFromDosageAndAllMissing() throws IOException {
        Path input=vcf(4,List.of(
            site(1,"R2=.95","GT:DS",List.of("0/0:1","0/0:1","1/1:1","1/1:1")),
            site(2,"R2=.","GT:DS",Collections.nCopies(4,"./.:."))),false);
        var sites=rows(run(input,"dosage"),"variants");
        // Conditional exact HWE weights for het=0,2,4 are 3,24,8, respectively.
        assertEquals(3.0/35,Double.parseDouble(sites.get(0).get("hwe_p")),1e-14);
        assertEquals("NA",sites.get(1).get("hwe_p"));
        assertEquals("NA",sites.get(1).get("selected_maf"));
        assertEquals("UNASSESSED",sites.get(1).get("r022_site"));
        assertEquals("FAIL",sites.get(1).get("r015_site_metrics"));
    }

    @Test void reportsExcludedAllelesAndKeepsSourceRecordIdentity() throws IOException {
        List<String> records=new ArrayList<>();
        for (String alleles:List.of("X\t1\tx\tA\tG","chrM\t1\tm\tA\tC","3\t1\tv\tA\tG,T",
                "3\t2\td\tA\t<DEL>","4\t1\ti\tC\tc")) {
            records.add(alleles+"\t.\tPASS\t.\tGT\t0/0");
        }
        records.add(site(7,".","GT",List.of("0/1")));
        records.add(site(8,".","GT",List.of("1/1")));
        Path output=run(vcf(1,records,false),"gt");
        assertEquals(List.of("NON_AUTOSOMAL_CONTIG","NON_AUTOSOMAL_CONTIG","MULTIALLELIC",
            "NON_LITERAL_DNA","IDENTICAL_ALLELES"),rows(output,"excluded").stream().map(r->r.get("reason")).toList());
        assertEquals(List.of("7","8"),rows(output,"variants").stream().map(r->r.get("pos")).toList());
    }

    @Test void rejectsInvalidCallsScoresAndHeaders() throws IOException {
        for (String record:List.of(site(1,".","GT:DS",List.of("0/1:NaN")),
                site(1,".","GT:DS",List.of("0/1:-.1")),site(1,".","DS",List.of("2.01")),
                site(1,"R2=1.01","GT",List.of("0/0")),site(1,"MAF=.6","GT",List.of("0/0")),
                site(1,"AF=.;AF=.5","GT",List.of("0/0")),site(1,".","GT",List.of("0")),
                site(1,".","GT",List.of("0/2")),site(1,".","DS:GT",List.of("1:0/1")))) {
            var p=vcf(1,List.of(record),false);
            assertThrows(IOException.class,()->run(p,"dosage"));
        }
        Path dup=vcf(2,List.of(site(1,".","GT",List.of("0/1","0/0"))),false);
        Files.writeString(dup,Files.readString(dup).replace("\ts0\ts1\n","\ts0\ts0\n"));
        assertThrows(IOException.class,()->run(dup,"gt"));
        assertThrows(IOException.class,()->run(dup,"guess"));
    }
}
