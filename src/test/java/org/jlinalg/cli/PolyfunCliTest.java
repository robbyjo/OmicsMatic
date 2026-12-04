/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.nio.file.*;
import java.sql.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class PolyfunCliTest {
    @TempDir Path dir;
    private Path input() throws Exception {
        try(var db=DriverManager.getConnection("jdbc:duckdb:");var sql=db.createStatement()) {
            for(var e:Map.of("snpvar_meta.chr1_7.parquet","(1,10,'ref1','G','A',0.0::FLOAT),(1,11,'ins','A','AC',0.125::FLOAT)",
                             "snpvar_meta.chr8_22.parquet","(8,99,'ref8','T','C',0.5::FLOAT)").entrySet()) {
                String file=dir.resolve(e.getKey()).toString().replace("'","''");
                sql.execute("COPY (SELECT * FROM (VALUES "+e.getValue()+") AS r(CHR,BP,SNP,A1,A2,snpvar_bin)) TO '"+file+"' (FORMAT PARQUET)");
            }
        }
        Path file=dir.resolve("stats.txt");
        Files.writeString(file,"SNP CHR BP A1 A2 Z\nm1 8 99 T C 4\nm2 1 10 A G 3\nm3 1 11 AC A 1\n");
        return file;
    }
    @Test void sourceOrientationAndAlignedInputStayExplicit() throws Exception {
        Path src=input(),result=Files.createDirectory(dir.resolve("results"));
        var manifest=new LinkedHashMap<String,Object>();var warnings=new ArrayList<String>();
        PolyfunPrior.extract(src,dir,dir,result,dir,2,true,manifest,warnings);
        assertEquals(1L,manifest.get("swapped_alleles"));assertEquals(1L,manifest.get("missing_variants"));
        var original=Files.readAllLines(result.resolve("priors.tsv"));var aligned=Files.readAllLines(result.resolve("finemap-input.tsv"));
        assertTrue(original.get(1).startsWith("1\t10\tref1\tG\tA\t3\t"));
        assertTrue(aligned.get(1).startsWith("1\t10\tref1\tG\tA\t-3.0\t"));
        assertEquals(.15625,Double.parseDouble(original.get(1).split("\\t")[6]),1e-10);
        assertTrue(Files.readString(dir.resolve("missing.tsv")).contains("m3\t1\t11\tAC\tA"));
    }
    @Test void invalidInputsAndUnavailableReferencesHaveDistinctOutcomes() throws Exception {
        Path src=input();Path out=dir.resolve("skipped");
        assertEquals(3,PolyfunCli.run(new String[]{"--method","priors","--sumstats",src.toString(),"--reference-dir",dir.toString(),"--out",out.toString()},System.out,System.err));
        assertFalse(Files.exists(out.resolve("results")));assertTrue(Files.readString(out.resolve("WARNINGS.md")).contains("Restore"));
        Files.writeString(src,"CHR BP A1 A2\n1 10 A G\n1 10 G A\n");
        var err=assertThrows(java.io.IOException.class,()->PolyfunPrior.extract(src,dir,dir,dir,dir,100,false,new HashMap<>(),new ArrayList<>()));
        assertTrue(err.getMessage().contains("Duplicate"));
    }
}
