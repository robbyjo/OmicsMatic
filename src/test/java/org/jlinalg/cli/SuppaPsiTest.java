/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import static org.junit.jupiter.api.Assertions.*;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;

class SuppaPsiTest {
    @TempDir Path dir;
    private static final String IOE="seqname\tgene_id\tevent_id\talternative_transcripts\ttotal_transcripts\n";
    private static final String IOI="seqname\tgene_id\tisoform_id\tinclusion_transcripts\ttotal_transcripts\n";
    private static final String QUANT="Name\tLength\tEffectiveLength\tTPM\tNumReads\n";
    private String file(String name,String content) throws IOException {
        return Files.writeString(dir.resolve(name),content).toString();
    }
    private int run(String dest,String... args) {
        var request=new ArrayList<>(List.of(args));request.add("--out");request.add(dir.resolve(dest).toString());
        var stream=new PrintStream(new ByteArrayOutputStream());
        return SuppaCli.run(request.toArray(String[]::new),stream,stream);
    }
    private List<String> read(String name) throws IOException {return Files.readAllLines(dir.resolve(name));}

    @Test void eventPsiPreservesNullsThresholdEqualityMembershipAndSourceOrdering() throws IOException {
        String x=file("x","one\ttwo\tthree\nT1\t2\t0\t4\nT2\t2\t0\t0\n");
        String e=file("e",IOE+"1\tG\tZ\tT1\tT1,T2\n1\tG\tA\tT2\tT1,T2\n1\tG\tM\tT2\tT2,absent\n1\tG\tZ\tT2\tT2\n");
        assertEquals(0,run("analysis","psi","--ioe",e,"--expression",x,"--total-filter","4","--save-tpm","true"));
        assertEquals(List.of("one\ttwo\tthree","A\t0.5\tnan\t0.0","M\tNA\tNA\tNA","Z\t0.5\tnan\t1.0"),read("analysis/events.psi"));
        assertEquals(List.of("one\ttwo\tthree","A\t4.0\t0.0\t4.0","M\tNA\tNA\tNA","Z\t4.0\t0.0\t4.0"),read("analysis/events.tpm"));
        String w=Files.readString(dir.resolve("analysis/WARNINGS.md"));assertTrue(w.contains("missing transcript"));assertTrue(w.contains("Duplicate event ID"));
        assertEquals(0,run("threshold","psi","--ioe",e,"--expression",x,"--total-filter","4.1","--save-tpm","true"));
        assertTrue(read("threshold/events.psi").contains("A\tnan\tnan\tnan"));assertTrue(read("threshold/events.tpm").contains("A\t4.0\t0.0\t4.0"));
    }
    @Test void isoformDenominatorUsesPresentTranscriptsWhileEventQuantificationNeedsThemAll() throws IOException {
        String x=file("x","P\tQ\nT2\t2\t0\nT1\t1\t0\n");
        String defs=file("iso",IOI+"1\tG\tG;T1\tT1\tT1,T2,T3\n1\tG\tG;T3\tT3\tT1,T2,T3\n1\tG\tG;T2\tT2\tT1,T2,T3\n");
        assertEquals(0,run("isoform","isoform-psi","--ioi",defs,"--expression",x));
        assertEquals(List.of("P\tQ","G;T1\t"+(1./3)+"\tnan","G;T2\t"+(2./3)+"\tnan"),read("isoform/isoforms.psi"));
        assertEquals(0,run("event","psi","--ioe",defs,"--expression",x));
        assertEquals("G;T1\tNA\tNA",read("event/events.psi").get(1));
    }
    @Test void invalidRowsAndRepeatedTranscriptMultiplicityAreDiagnosed() throws IOException {
        String x=file("x","one\nA\t1\n# a comment\nA\tnot-number\nA\t2\nB\t4\nC\tnan\n");
        String e=file("e",IOE+"1\tg\tincomplete\n1\tg\tno\tB\tA\n1\tg\tyes\tA,A\tA,A,B\n1\tg\tundefined\tA\tA,C\n");
        assertEquals(0,run("issues","psi","--ioe",e,"--expression",x,"--save-tpm","true"));
        assertEquals(List.of("one","undefined\tnan","yes\t0.5"),read("issues/events.psi"));
        assertEquals("yes\t8.0",read("issues/events.tpm").get(2));
        String w=Files.readString(dir.resolve("issues/WARNINGS.md"));
        assertTrue(w.contains("last valid row"));assertTrue(w.contains("multiplicity"));assertTrue(w.contains("invalid number"));
    }
    @Test void salmonMatchesByExactIdAcrossPermutedQuantFilesAndRequiresExplicitVersionConversion() throws IOException {
        String a="ENST0001.10\t100\t80\t25\t10\n",b="ENST0002.3_PAR_Y\t200\t180\t75\t20\n";
        file("a.sf",QUANT+a+b);file("b.sf",QUANT+b.replace("75","80")+a.replace("25","20"));
        String samples=file("samples","sample\tquant\ncase\ta.sf\ncontrol\tb.sf\n");
        assertEquals(0,run("raw","salmon-matrix","--samples",samples));
        assertEquals(List.of("case\tcontrol","ENST0001.10\t25.0\t20.0","ENST0002.3_PAR_Y\t75.0\t80.0"),read("raw/expression.tsv"));
        assertEquals(0,run("stable","salmon-matrix","--samples",samples,"--transcript-ids","ensembl-stable"));
        assertTrue(read("stable/expression.tsv").contains("ENST0002_PAR_Y\t75.0\t80.0"));
        assertTrue(read("stable/transcript-ids.tsv").contains("ENST0001.10\tENST0001\t100"));
        file("a.sf",QUANT+a+a.replace(".10",".11"));
        assertEquals(2,run("ambiguous","salmon-matrix","--samples",samples,"--transcript-ids","ensembl-stable"));
        assertFalse(Files.exists(dir.resolve("ambiguous/expression.tsv")));assertTrue(Files.readString(dir.resolve("ambiguous/WARNINGS.md")).contains("collision"));
    }
    @Test void absentFileSkipsAndInvalidHeaderFailsWithoutPublishingScientificOutputs() throws IOException {
        String x=file("x","transcript_id\tsample\nT1\t2\n"),e=file("e",IOE);
        assertEquals(2,run("invalid","psi","--expression",x,"--ioe",e));
        assertFalse(Files.exists(dir.resolve("invalid/events.psi")));
        assertEquals(3,run("missing","psi","--expression",x,"--ioe",dir.resolve("absent").toString()));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("SKIP3"));
        assertEquals(2,run("missing","psi","--expression",x,"--ioe",e));
        assertTrue(Files.readString(dir.resolve("missing/WARNINGS.md")).contains("SKIP3"));
    }
    @Test void isoformGtfUsesSeparateDenominatorsForDisconnectedLoci() throws IOException {
        String gtf=file("loci.gtf",
                "19\tsource\texon\t700\t710\t.\t+\t.\tgene_id \"g\"; transcript_id \"far\";\n"+
                "19\tsource\texon\t110\t160\t.\t+\t.\tgene_id \"g\"; transcript_id \"late\";\n"+
                "19\tsource\texon\t100\t150\t.\t+\t.\tgene_id \"g\"; transcript_id \"early\";\n");
        String x=file("tpm","one\nearly\t3\nlate\t1\nfar\t6\n");
        assertEquals(0,run("iso","isoform-psi","--gtf",gtf,"--expression",x));
        assertEquals(List.of("one","g_locus1;early\t0.75","g_locus1;late\t0.25","g_locus2;far\t1.0"),read("iso/isoforms.psi"));
    }
}
