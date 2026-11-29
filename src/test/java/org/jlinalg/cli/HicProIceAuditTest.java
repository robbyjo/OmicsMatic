package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.omics.contact.HicProContactAudit;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;
class HicProIceAuditTest {
    @TempDir Path temporary;
    Path write(String name,String text)throws IOException{Path p=temporary.resolve(name);Files.writeString(p,text);return p;}
    static HicProContactAudit.Matrix raw(){return new HicProContactAudit.Matrix(1000,List.of(new HicProContactAudit.Chromosome("chr1",5000,0,5)),5,Map.of(HicProContactAudit.key(0,2),8L,HicProContactAudit.key(1,2),4L),12,12,0);}
    @Test void filteredNanAndSourceTailOmissionRemainExplicitAndDoNotCertifyConvergence()throws Exception{
        var r=HicProIceAudit.inspect(raw(),write("matrix","1\t3\t1.000000\n"),write("bias","2.0\nnan\n4.0\n"),HicProDataTest.capacity(),()->{});assertEquals(1,r.get("original_nan_biases_preserved"));assertEquals(2,r.get("source_omitted_tail_bins"));assertEquals(false,r.get("convergence_certified_by_this_audit"));assertEquals(false,r.get("normalization_reportable_without_separate_convergence_evidence"));
    }
    @Test void wrongValuesMissingPixelsAndInventedTailBiasesFail()throws Exception{
        Path bias=write("bias","2\nnan\n4\n");int i=0;for(String matrix:List.of("1\t3\t1.000002\n","","1\t3\t1.000000\n2\t3\t0.500000\n")){Path p=write("m"+i++,matrix);assertThrows(IOException.class,()->HicProIceAudit.inspect(raw(),p,bias,HicProDataTest.capacity(),()->{}));}Path matrix=write("m","1\t3\t1.000000\n");assertThrows(IOException.class,()->HicProIceAudit.inspect(raw(),matrix,write("long","2\nnan\n4\nnan\nnan\n"),HicProDataTest.capacity(),()->{}));
    }
    @Test void infinityAndNonpositiveBiasesCannotBecomeReportableNormalization()throws Exception{
        int i=0;for(String bad:List.of("Infinity","0","-2","NaN")){Path p=write("b"+i++,bad+"\nnan\n4\n");assertThrows(IOException.class,()->HicProIceAudit.inspect(raw(),write("m"+bad,"1\t3\t1.000000\n"),p,HicProDataTest.capacity(),()->{}));}
    }
}
