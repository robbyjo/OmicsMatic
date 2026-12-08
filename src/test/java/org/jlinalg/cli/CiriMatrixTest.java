/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

final class CiriMatrixTest {
    @TempDir Path dir;
    private static final String HEADER="## Total_Reads: 400\n## Mapped_Reads: 370\n## Circular_Reads: 21\n";
    private String row(String id,String reads,String ratio,String annotation) {
        return "chr1\tCIRIquant\tcircRNA\t10\t90\t.\t+\t.\tcirc_id \""+id+"\"; circ_type \"exon\"; bsj \""+
                reads+"\"; fsj \"2\"; junc_ratio \""+ratio+"\"; "+annotation+"\n";
    }
    private void samples(String entries,List<String> warnings) throws IOException {
        CiriMatrix.matrix(Files.writeString(dir.resolve("samples"),entries),dir,new LinkedHashMap<>(),warnings);
    }
    @Test void libraryAndMatricesFollowSourceOrderingAndPresence() throws IOException {
        Files.writeString(dir.resolve("later"),HEADER+row("chr1:10|90","3.5","0.123456789012345","gene_name \"A,B\";"));
        Files.writeString(dir.resolve("early"),HEADER+row("chr1:10|50","0.0","0.00001",""));
        var warnings=new ArrayList<String>();
        samples("Z later case subject1\nA early control subject1\n",warnings);
        assertTrue(warnings.isEmpty());
        assertEquals("Sample,Total,Mapped,Circular,Group,Subject\nA,400,370,21,control,subject1\nZ,400,370,21,case,subject1\n",Files.readString(dir.resolve("library.csv")));
        assertEquals("circ_id,A,Z\nchr1:10|50,0.0,0\nchr1:10|90,0,3.5\n",Files.readString(dir.resolve("bsj.csv")));
        assertEquals("circ_id,A,Z\nchr1:10|50,1e-05,0\nchr1:10|90,0,0.123456789012\n",Files.readString(dir.resolve("ratio.csv")));
        assertTrue(Files.readString(dir.resolve("circ.csv")).contains("\"chr1:10|90\",\"+\",\"exon\",\"NA\",\"A,B\",\"NA\""));
    }
    @Test void lastOccurrenceAndSampleListAnnotationOrderMatchOriginal() throws IOException {
        String id="chr1:10|90";
        Files.writeString(dir.resolve("first"),HEADER+row(id,"1","0.2","gene_name \"one\";")+row(id,"2","0.3","gene_name \"two\";"));
        Files.writeString(dir.resolve("second"),HEADER+row(id,"3","0.4","gene_name \"three\";"));
        var warnings=new ArrayList<String>();
        samples("Z first X\nA second Y\n",warnings);
        assertFalse(warnings.isEmpty());
        assertEquals("circ_id,A,Z\nchr1:10|90,3.0,2.0\n",Files.readString(dir.resolve("bsj.csv")));
        assertTrue(Files.readString(dir.resolve("circ.csv")).contains("\"three\""));
    }
    @Test void mixedPairingAndMissingLibraryMetadataProduceActionableFailure() throws IOException {
        Files.writeString(dir.resolve("empty-valid"),HEADER);
        var warnings=new ArrayList<String>();
        assertTrue(assertThrows(IOException.class,()->samples("A empty-valid healthy one\nB empty-valid healthy\n",warnings)).getMessage().contains("subject"));
        Files.writeString(dir.resolve("no-header"),row("a","1","1",""));
        assertTrue(assertThrows(IOException.class,()->samples("A no-header test\n",warnings)).getMessage().contains("Total_Reads"));
    }
}
