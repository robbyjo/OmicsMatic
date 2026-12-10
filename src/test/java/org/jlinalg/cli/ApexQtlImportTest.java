/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class ApexQtlImportTest {
    @TempDir Path dir;
    @Test void sourceAndDriverAreRequiredAndDriverIsPackaged() throws Exception {
        assertNotNull(ApexQtlImport.class.getResource("/org/jlinalg/cli/apex2r-import.R"));
        var bytes=new ByteArrayOutputStream();
        try(var out=new PrintStream(bytes)) {
            assertEquals(0,ApexQtlCli.run(new String[]{"import-original","--help"},out,out));
            assertTrue(bytes.toString().contains("--build"));
            Path dest=dir.resolve("out");
            assertEquals(3,ApexQtlCli.run(new String[]{"import-original","--build","GRCh38","--out",dest.toString()},out,out));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("--source-dir"));
            assertFalse(Files.exists(dest.resolve("scores.tsv")));
        }
    }
    @Test void geneListCanonicalizesOrderAndRejectsRepeatedIds() throws Exception {
        Path input=dir.resolve("genes"),copy=dir.resolve("copy");
        Files.writeString(input,"gene\nZ\nA\n");
        assertEquals(Set.of("A","Z"),ApexQtlImport.genes(input,copy));
        assertEquals("gene\nA\nZ\n",Files.readString(copy));
        Files.writeString(input,"gene\nZ\nA\nZ\n");
        assertThrows(IOException.class,()->ApexQtlImport.genes(input,copy));
    }
    @Test void encodedCovarianceKeepsStoredValuesAndRequiresMatchingReceipt() throws Exception {
        Path scores=dir.resolve("scores.tsv"),cov=dir.resolve("covariance.tsv");
        Files.writeString(scores,"gene\tstudy\tbuild\tvariant\tn\tnull_df\tnull_rss\tscore\tvariance\n"
                +"G\tS\tGRCh38\t1:10:A:C\t104\t100\t100\t5\t1\nG\tS\tGRCh38\t1:20:A:G\t104\t100\t100\t5\t1\n"
                +"G\tS\tGRCh38\t1:30:A:T\t104\t100\t100\t4\t1\n");
        Files.writeString(cov,"gene\tstudy\tvariant1\tvariant2\tcovariance\nG\tS\t1:10:A:C\t1:20:A:G\t1.001\n"
                +"G\tS\t1:10:A:C\t1:30:A:T\t0\nG\tS\t1:20:A:G\t1:30:A:T\t0\n");
        String[] args={"stepwise","--scores",scores.toString(),"--covariance",cov.toString(),"--pvalue","0.01","--out",dir.resolve("strict").toString()};
        try (var log=new PrintStream(OutputStream.nullOutputStream())) {
            assertEquals(2,ApexQtlCli.run(args,log,log));
            String zero="0".repeat(64);
            var parts=new HashMap<String,String>();
            for (String name:List.of(".vcov.bin",".vcov.idx.gz",".cis_gene_table.txt.gz",".cis_sumstats.txt.gz")) parts.put(name,zero);
            String digest=FollowupSupport.hash(cov);
            ApexStorePrecision.write(dir,Map.of("source_commit",Apex2rCli.COMMIT,"source_sha256",Apex2rCli.PINS,
                    "driver_sha256",ApexStorePrecision.packagedReaderHash(),"cohort_files_sha256",Map.of("S",parts),
                    "scores_sha256",FollowupSupport.hash(scores),"covariance_sha256",digest,"build","GRCh38",
                    "studies_sha256",zero,"genes_sha256",zero));
            Path dest=dir.resolve("encoded");
            args[args.length-1]=dest.toString();
            assertEquals(0,ApexQtlCli.run(args,log,log));
            assertTrue(Files.readString(dest.resolve("covariance-qc.tsv")).contains("ORIGINAL_STORE\t1\tINCONSISTENT"));
            assertTrue(Files.readString(dest.resolve("covariance-discrepancies.tsv")).contains("1:10:A:C\t1:20:A:G\t1.001"));
            assertTrue(Files.readString(dest.resolve("WARNINGS.md")).contains("covariance-qc.tsv"));
            var selected=Files.readAllLines(dest.resolve("signals.tsv"));
            assertEquals(3,selected.size());assertTrue(selected.get(1).contains("1:10:A:C"));assertTrue(selected.get(2).contains("1:30:A:T"));
            assertEquals(digest,FollowupSupport.hash(cov));
            Path moved=dir.resolve("moved");
            Files.move(dir.resolve(ApexStorePrecision.FILENAME),moved);
            var explicit=new ArrayList<>(List.of(args));explicit.add("--import-receipt");explicit.add(moved.toString());
            explicit.set(args.length-1,dir.resolve("explicit").toString());
            assertEquals(0,ApexQtlCli.run(explicit.toArray(String[]::new),log,log));
            Files.writeString(cov,Files.readString(cov).replace("1.001","1.002"));
            explicit.set(args.length-1,dir.resolve("changed").toString());
            assertEquals(2,ApexQtlCli.run(explicit.toArray(String[]::new),log,log));
            assertFalse(Files.exists(dir.resolve("changed/signals.tsv")));
        }
    }

    @Test void independentlyCountsCompleteLocalCovarianceAndMatchesSummary() throws Exception {
        Files.writeString(dir.resolve("scores.tsv"),"gene\tstudy\tbuild\tvariant\tn\tnull_df\tnull_rss\tscore\tvariance\n"
                   +"G\tS\tGRCh38\t1:10:A:C\t10\t8\t8\t1\t1\nG\tS\tGRCh38\t1:20:A:G\t10\t8\t8\t0\t1\n");
        Path cov=dir.resolve("covariance.tsv"),summary=dir.resolve("import-summary.tsv");
        String header="gene\tstudy\tvariant1\tvariant2\tcovariance\n";
        Files.writeString(cov,header+"G\tS\t1:10:A:C\t1:20:A:G\t0\n");
        Files.writeString(summary,"gene\tstudy\tvariants\tcovariances\nG\tS\t2\t1\n");
        assertEquals(1,ApexQtlImport.verify(dir,Set.of("G"),Set.of("S"),"GRCh38").size());
        Files.writeString(summary,"gene\tstudy\tvariants\tcovariances\nG\tS\t2\t0\n");
        assertThrows(IOException.class,()->ApexQtlImport.verify(dir,Set.of("G"),Set.of("S"),"GRCh38"));
        Files.writeString(cov,header);
        assertThrows(IOException.class,()->ApexQtlImport.verify(dir,Set.of("G"),Set.of("S"),"GRCh38"));
    }
}
