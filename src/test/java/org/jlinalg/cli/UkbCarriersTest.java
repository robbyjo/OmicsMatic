/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class UkbCarriersTest {
    @TempDir Path dir;
    static final String ANNOTATION="gene variant chrom consequence kind gnomad_global gnomad_popmax gnomad_hom "
            +"ukb_maf qc_fail revel mtr_percentile gene_mtr_percentile cadd cds_overlap\n";
    static final String INPUT="sample ancestry wes wgs freemix ccds10 sex_match phenotype\n";
    static final String CALLS="gene variant sample genotype\n";
    static final String A="G a X missense_variant SNV 0 0 0 0 0 0.45 18 65 20 0\n";
    static final String B=A.replace("G a","G b");
    static final String PAIRS="G a S0 1\nG a S1 1\nG a S2 HEMI\nG a S3 NA\nG a S4 2\nG a S5 2\n"
            +"G b S0 1\nG b S1 0\nG b S3 0\nG b S4 NA\nG b S6 1\n";

    private String file(String s) throws IOException {
        return Files.writeString(Files.createTempFile(dir,"test",".tsv"),s.replace(' ','\t')).toString();
    }

    private static String people() {
        StringBuilder s=new StringBuilder(INPUT);
        for (int i=0;i<14;i++) s.append("S").append(i).append(" NFE 1 1 .04 .945 1 ").append(i<7?1:0).append("\n");
        return s.toString();
    }

    private Path invoke(int code,String samples,String variants,String calls,String... overrides) throws Exception {
        var opts=new LinkedHashMap<String,String>();
        opts.put("samples",file(samples));
        opts.put("variants",file(ANNOTATION+variants));
        opts.put("genotypes",file(CALLS+calls));
        opts.put("type","binary");
        opts.put("trait","test");
        opts.put("panel","WGS");
        opts.put("ptv-revel","require");
        opts.put("rec-single","exclude");
        opts.put("unlisted","reference");
        var result=dir.resolve(UUID.randomUUID().toString());
        opts.put("out",result.toString());
        for (int i=0;i<overrides.length;i+=2) opts.put(overrides[i],overrides[i+1]);
        var args=new ArrayList<>(List.of("carriers"));
        opts.forEach((k,v)->{args.add("--"+k);args.add(v);});
        var log=new ByteArrayOutputStream();
        try (var stream=new PrintStream(log)) {
            assertEquals(code,UkbCollapseMetaCli.run(args.toArray(String[]::new),stream,stream),log::toString);
        }
        assertTrue(Files.readString(result.resolve("analysis-status.json")).contains("\"exit_code\":"+code));
        if (code!=0) try (var list=Files.list(result)) {
            assertFalse(list.anyMatch(f->f.toString().endsWith(".tsv")));
        }
        return result;
    }
    static String text(Path dir,String name) throws IOException {
        return Files.readString(dir.resolve(name+".tsv")).replace('\t',' ');
    }

    @Test void dosageAndMissingnessAreAnalyzedPerMask() throws Exception {
        var d=invoke(0,people(),A+B,PAIRS,"individuals","yes");
        assertTrue(text(d,"binary").contains("test G WGS.CDS.rec NFE 4 0 0 7"));
        assertTrue(text(d,"binary").contains("test G WGS.CDS.UR NFE 6 0 0 7"));
        var s=text(d,"assignments");
        for (int i:new int[]{0,2,4,5}) assertTrue(s.contains("WGS.CDS.rec NFE S"+i+" CARRIER"));
        assertTrue(s.contains("WGS.CDS.rec NFE S3 UNKNOWN"));
        assertTrue(s.contains("WGS.CDS.rec NFE S1 SINGLE_EXCLUDED"));
        assertTrue(text(d,"counts").contains("G WGS.CDS.rec NFE 2 4 7 1 2 NA LOW_MARGIN"));
        var b=invoke(0,people(),A+B,PAIRS,"rec-single","noncarrier");
        assertTrue(text(b,"binary").contains("WGS.CDS.rec NFE 4 2 0 7"));
        assertFalse(Files.exists(b.resolve("assignments.tsv")));
        var m=invoke(0,people(),A+B,PAIRS,"unlisted","missing");
        assertTrue(text(m,"binary").contains("WGS.CDS.rec NFE 4 0 0 0"));
    }

    @Test void pairedSampleFiltersAndGeneCautions() throws Exception {
        var d=invoke(0,people()+"O ASJ 1 0 0 1 1 1\nP AFR 1 1 .0401 1 1 1\nQ AFR 1 1 .04 .944 1 1\n"
                +"R SAS 1 1 .04 .945 0 1\nT EAS 1 1 .04 .945 1 NA\n",A+B,PAIRS);
        assertTrue(text(d,"binary").lines().skip(1).allMatch(l->l.contains(" NFE ")));
        String w=Files.readString(d.resolve("WARNINGS.md"));
        for (var code:List.of("UNPAIRED","FREEMIX","COVERAGE","SEX_MISMATCH","NO_TRAIT","CAUTION FILTER SKIPPED"))
            assertTrue(w.contains(code),w);
        var masked=invoke(0,people(),A+B,PAIRS,"cautions",file("gene\nG\n"),"individuals","yes");
        assertEquals(1,text(masked,"binary").lines().count());
        assertEquals(1,text(masked,"assignments").lines().count());
        assertTrue(text(masked,"counts").contains("CAUTION"));
        assertTrue(Files.readString(masked.resolve("WARNINGS.md")).contains("NO_RESULT"));
    }

    @Test void missingAndMalformedInputsAreDistinct() throws Exception {
        invoke(3,people(),A+B,PAIRS,"genotypes",dir.resolve("absent.tsv").toString());
        invoke(2,people(),A+B,PAIRS,"unlisted","error");
        invoke(2,people(),B+A,PAIRS);
        invoke(2,people(),A+A,PAIRS);
        invoke(2,people(),A,PAIRS);
        invoke(2,people(),A+B,PAIRS+"G a S1 1\n");
        invoke(2,people(),A+B,PAIRS+"G b S0 1\n");
        invoke(2,people(),A+B,PAIRS+"G b ghost 0\n");
        invoke(2,people(),(A+B).replace(" X "," 22 "),PAIRS);
        invoke(2,people(),A+B,PAIRS,"transform","within");
        invoke(2,people().replace("S2 ","S1 "),A+B,PAIRS);
    }

    @Test void quantitativeValueGateBeforeRegression() throws Exception {
        String samples=people().replace("phenotype\n","phenotype age sex pc1 pc2 pc3 pc4 batch\n")
                .replaceAll("(?m)(\\.945 1 [01])$","$1 40 1 0 0 0 0 A");
        var d=invoke(0,samples,A+B,PAIRS,"type","quantitative","transform","within");
        assertTrue(text(d,"counts").contains("TOO_FEW_VALUES"));
        assertEquals(1,text(d,"quantitative").lines().count());
    }
}
