/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.zip.GZIPOutputStream;
import org.apache.commons.compress.archivers.tar.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import org.junit.jupiter.params.ParameterizedTest;
import org.junit.jupiter.params.provider.ValueSource;
import static org.junit.jupiter.api.Assertions.*;

final class RetentionQtlCliTest {
    @TempDir Path temp;
    private Path run(int exit,String source,Path input,String... extras) throws Exception {
        var dest=temp.resolve("result");
        var args=new ArrayList<>(List.of("retention-qtl","--source",source,"--input",input.toString(),"--out",dest.toString()));
        args.addAll(List.of(extras));
        var messages=new ByteArrayOutputStream();
        var stream=new PrintStream(messages);
        int code=StudyStatsCli.run(args.toArray(String[]::new),stream,stream);
        assertEquals(exit,code,messages.toString());
        assertFalse(Files.exists(dest.resolve("work")));
        String note=Files.readString(dest.resolve("WARNINGS.md"));
        if (exit!=0) {
            assertTrue(note.contains(exit==2?"FAIL2":"SKIP3"));
            for (String name:List.of("fits.tsv","filter.tsv","leads.tsv","rejected.tsv"))
                assertFalse(Files.exists(dest.resolve(name)));
        }
        return dest;
    }

    @Test void observedPairsWithMissingValues() throws Exception {
        var path=Files.writeString(temp.resolve("p"),"pi\tsnp\n0.1\t0\n0.5\t1\n0.7\t2\nNA\t0\n0.5\tNA\n");
        var result=run(0,"pairs",path);
        var row=Files.readAllLines(result.resolve("fits.tsv")).get(1).split("\t");
        assertEquals("3",row[0]);
        assertEquals(.3,Double.parseDouble(row[2]),1e-13);
        assertEquals("ok",row[7]);
    }

    @ParameterizedTest @ValueSource(strings={"0.2\t-1","0.4\t0.5","0.2\t3","NaN\t0","1.1\t1","-0.1\t1"})
    void invalidPairs(String pair) throws Exception {
        run(2,"pairs",Files.writeString(temp.resolve("p"),"pi\tsnp\n"+pair+"\n"));
    }

    @Test void noImplicitAdjustmentOfSelectedPairs() throws Exception {
        run(2,"pairs",Files.writeString(temp.resolve("p"),"pi\tsnp\n0.25\t1\n"),"--covariates","ignored.tsv");
    }

    @Test void insufficientRosterIsSkipped() throws Exception {
        var samples=Files.writeString(temp.resolve("s"),"column\tsample\n1\tA\n2\tB\n");
        run(3,"siri",samples,"--samples",samples.toString(),"--measure","body");
    }

    @Test void rosterOrderIsExplicit() throws Exception {
        var s=Files.writeString(temp.resolve("s"),"column\tsample\n2\tB\n1\tA\n");
        run(2,"siri",s,"--samples",s.toString(),"--measure","junction");
    }

    @Test void quantiles() {
        double[] x={0,.2,.6,1};
        assertEquals(.06,RetentionTissue.quantile(x,4,.1),1e-14);
        assertEquals(.88,RetentionTissue.quantile(x,4,.9),1e-14);
        assertEquals(0,RetentionTissue.quantile(x,1,.9));
        assertTrue(Double.isNaN(RetentionTissue.quantile(x,0,.9)));
    }

    @Test void useLogPBeforeDistanceAndName() {
        var lead=new RetentionLeads("x",1,100);
        lead.observe("a",50,0,-800,.25);
        lead.observe("b",51,0,-801,.25);
        lead.observe("c",50,0,-801,.25);
        lead.observe("d",55,0,-801,.25);
        assertEquals("b",lead.best);
        assertEquals(3,lead.ties);
        assertEquals(1,lead.distance2);
    }

    private Path archive(String entry,String content) throws Exception {
        var path=temp.resolve("tissue.tar.gz");
        try (var tar=new TarArchiveOutputStream(new GZIPOutputStream(Files.newOutputStream(path)))) {
            byte[] bytes=content.getBytes(StandardCharsets.UTF_8);
            var e=new TarArchiveEntry(entry);
            e.setSize(bytes.length);tar.putArchiveEntry(e);tar.write(bytes);tar.closeArchiveEntry();
        }
        return path;
    }

    @Test void retainRejectedAndUnexpectedSummaryRows() throws Exception {
        String id="chr2_201000_201001_+";
        var path=archive("Heart/chr2/"+id,
            "chr2_1000_A_G_b38\t1e-5\t0.05\n"+
            "chr2_999_A_G_b38\t1e-7\t0.3\n"+
            "chr2_200001_A_T_b38\tchr2_200010_A_T_b38\t0.28\n"+
            "chr2_200100_A_C_b38\t1e-10\t0.01\n"+
            "chr2_200200_A_AC_b38\t1e-5\t0.12\n"+
            "chr2_201000_A_G_b38\tNaN\t0.1\n");
        var result=run(0,"zenodo",path);
        var lead=Files.readAllLines(result.resolve("leads.tsv")).get(1).split("\t");
        assertEquals("chr2_200200_A_AC_b38",lead[1]);
        assertEquals("true",lead[6]);assertEquals("2",lead[7]);
        assertEquals("2",lead[8]);assertEquals("4",lead[9]);assertEquals("partial",lead[10]);
        assertEquals(5,Files.readAllLines(result.resolve("rejected.tsv")).size());
    }

    @Test void emptySummaryIsNotEvidenceOfNoAssociation() throws Exception {
        var p=archive("T/chr1/chr1_1200_1400_+", "");
        var result=run(0,"zenodo",p);
        assertTrue(Files.readString(result.resolve("leads.tsv")).contains("no_tests"));
    }

    @Test void rejectUnexpectedArchiveLayout() throws Exception {
        run(2,"zenodo",archive("foo/bar/chr3_100_200_+","ignored\n"));
    }
}
