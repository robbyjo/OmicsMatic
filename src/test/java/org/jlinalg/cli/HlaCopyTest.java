/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HlaCopyTest {
    @TempDir Path tmp;
    static final String HEADER="allele\tposition\ttumor\tnormal\n";
    static final String SITES="site1\tsite2\tunique_tumor1\tunique_normal1\tunique_tumor2\tunique_normal2\n";
    static final String DEPTHS=HEADER+
            "1\t1\t30\t20\n2\t1\t10\t20\n1\t2\t20\t20\n2\t2\t20\t20\n"+
            "1\t151\t60\t20\n2\t151\t20\t20\n1\t301\t15\t20\n2\t301\t5\t20\n"+
            "1\t451\t25\t20\n2\t451\t20\t20\n1\t500\t35\t20\n2\t500\t5\t20\n";
    static final String ONE="1\t1\t5\t9\t1\t9\n";
    static final String PAIRS=SITES+ONE+"2\t2\t4\t5\t1\t4\n151\t151\t6\t7\t2\t5\n301\t301\t5\t7\t2\t3\n";

    Path run(int code,String depths,String pairs,String... options) throws IOException {
        var dest=tmp.resolve(UUID.randomUUID().toString());
        var args=new ArrayList<>(List.of("estimate","--coverage",tmp.resolve("coverage").toString(),
                "--pairs",tmp.resolve("pairs").toString(),"--region","test","--allele1","a","--allele2","b",
                "--normal-total","1600","--tumor-total","1600","--ploidy","2","--purity","1","--out",dest.toString()));
        if (depths!=null) Files.writeString(tmp.resolve("coverage"),depths);
        Files.writeString(tmp.resolve("pairs"),pairs);
        for (int i=0;i<options.length;i+=2) {
            int pos=args.indexOf(options[i]);
            if (pos>=0) args.set(pos+1,options[i+1]);
            else { args.add(options[i]); args.add(options[i+1]); }
        }
        var log=new ByteArrayOutputStream();
        try (var ps=new PrintStream(log)) {
            assertEquals(code,HlaCopyCli.run(args.toArray(String[]::new),ps,ps),log::toString);
        }
        assertTrue(Files.readString(dest.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) for (String f:List.of("sites","prediction","review"))
            assertFalse(Files.exists(dest.resolve(f+".tsv")));
        return dest;
    }

    static List<Map<String,String>> read(Path p,String name) throws IOException {
        try (var t=AnalysisFileSupport.open(p.resolve(name+".tsv"))) {
            return t.stream().map(org.apache.commons.csv.CSVRecord::toMap).toList();
        }
    }
    static double n(Map<String,String> row,String field) {
        return Double.parseDouble(row.get(field));
    }

    @Test void combinedAndSeparateModels() throws IOException {
        var out=run(0,DEPTHS,PAIRS,"--sequenza-minor","0");
        var rows=read(out,"sites");
        assertEquals(4,rows.size());
        var r=rows.get(0);
        assertEquals(1.5,n(r,"nAcombined"),1e-13);
        assertEquals(.5,n(r,"nBcombined"),1e-13);
        assertEquals(.75,n(r,"expectedBAF"),1e-13);
        var pred=read(out,"prediction").get(0);
        assertEquals(1.25,n(pred,"HLA_type1copyNum_withBAF"),1e-13);
        assertEquals("b",pred.get("LossAllele"));
        assertEquals("a",pred.get("KeptAllele"));
        assertEquals("SEQUENZA_ONLY",read(out,"review").get(0).get("comparison"));
    }

    @Test void rightEndpointContributesToDepthNotMembership() throws IOException {
        var r=read(run(0,DEPTHS,PAIRS),"sites");
        assertEquals(1,n(r.get(0),"binNum"));
        assertEquals(151,n(r.get(2),"binNum"));
        assertEquals(301,n(r.get(3),"binNum"));
        assertEquals(Math.log(1.25)/Math.log(2),n(r.get(0),"binlogRCombined"),1e-13);
        assertEquals(1.875,n(r.get(0),"nAcombinedBin"),1e-13);
        assertEquals(1.25,n(r.get(1),"nAcombinedBin"),1e-13);
    }

    @Test void firstObservationInEachBinAndMergedTail() throws IOException {
        var out=run(0,DEPTHS,PAIRS+"451\t451\t2\t2\t2\t3\n500\t500\t6\t1\t1\t3\n");
        var r=read(out,"sites");
        assertEquals(301,n(r.get(5),"binNum"));
        double[] selected={n(r.get(0),"nAcombinedBin"),n(r.get(2),"nAcombinedBin"),n(r.get(3),"nAcombinedBin")};
        Arrays.sort(selected);
        assertEquals(selected[1],n(read(out,"prediction").get(0),"HLA_type1copyNum_withBAFBin"),1e-13);
    }

    @Test void keepNegativeCopyAndInsufficientEvidence() throws IOException {
        var out=run(0,DEPTHS,SITES+ONE,"--purity","0.25");
        var pred=read(out,"prediction").get(0);
        assertEquals(-1,n(pred,"HLA_type2copyNum_withBAF"),1e-13);
        assertEquals("NA",pred.get("HLA_type2copyNum_withBAFBin_upper"));
        assertEquals("NA",pred.get("PVal_unique"));
        assertEquals("INCOMPLETE",read(out,"review").get(0).get("comparison"));
    }

    @Test void strictNormalFilterAndEmptyAnalysis() throws IOException {
        var out=run(0,DEPTHS,PAIRS,"--min-depth","20");
        assertTrue(read(out,"sites").isEmpty());
        assertEquals("NA",read(out,"prediction").get(0).get("LossAllele"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void missingAllelePositionsAreExcluded() throws IOException {
        var out=run(0,DEPTHS.replace("2\t151\t20\t20\n",""),PAIRS);
        assertEquals("3",read(out,"prediction").get(0).get("numMisMatchSitesCov"));
        assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("1 pairs lack"));
    }

    @Test void zeroTumorCounts() throws IOException {
        var out=run(0,DEPTHS.replace("1\t1\t30\t20","1\t1\t0\t20").replace("2\t1\t10\t20","2\t1\t0\t20"),PAIRS);
        var r=read(out,"sites").get(0);
        assertEquals("NA",r.get("BAFcombined"));
        assertEquals("NA",r.get("nAcombined"));
        assertEquals("-Inf",r.get("logRcombined"));
    }

    @Test void repeatedSiteWithDifferentPartner() throws IOException {
        var out=run(0,DEPTHS,SITES+ONE+"1\t2\t5\t9\t0\t2\n");
        var r=read(out,"sites");
        assertEquals(1,r.size());
        assertEquals(15,n(r.get(0),"TumorCov_type2"));
        assertEquals("2",read(out,"prediction").get(0).get("numMisMatchSitesCov"));
    }

    @Test void scalingAndPurity() throws IOException {
        var out=run(0,DEPTHS,PAIRS,"--normal-total","3200","--purity","0.8","--ploidy","1.8");
        var r=read(out,"sites").get(0);
        assertEquals(1,n(r,"logRcombined"));
        assertEquals((-.2+.75*2*1.84)/.8,n(r,"nAcombined"),1e-13);
    }

    @Test void failClosedForBadInputs() throws IOException {
        run(3,null,PAIRS);
        for (String d:List.of(DEPTHS+"1\t1\t5\t13\n",DEPTHS+"3\t1\t1\t3\n",HEADER+"1\t1\t0\t-1\n"))
            run(2,d,PAIRS);
        for (String bad:List.of(PAIRS+ONE,SITES+ONE+ONE,SITES+ONE+"1\t2\t1\t9\t0\t2\n",
                SITES+"1\t1\t-1\t0\t0\t0\n",SITES+"1\t1\t0\n")) run(2,DEPTHS,bad);
        for (String key:List.of("--normal-total","--tumor-total","--purity","--ploidy"))
            run(2,DEPTHS,PAIRS,key,"0");
        run(2,DEPTHS,PAIRS,"--allele1","b");
        run(2,DEPTHS,PAIRS,"--purity","1.1");
        run(2,HEADER+"1\t1\t1\t13\n2\t1\t1\t16\n",SITES+ONE);
    }
}
