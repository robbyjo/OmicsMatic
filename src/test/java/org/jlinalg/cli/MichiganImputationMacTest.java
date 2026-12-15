/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class MichiganImputationMacTest {
    @TempDir Path temp;
    private static String row(int pos,String alt,String quality,String... calls) {
        return "1\t"+pos+"\trs"+pos+"\tA\t"+alt+"\t.\tPASS\t"+quality+"\tGT:DS\t"+String.join("\t",calls)+"\n";
    }
    private Path run(String source,String rows,String list,String quality) throws Exception {
        Path input=temp.resolve("source.vcf");
        Files.writeString(input,"##fileformat=VCFv4.2\n##FORMAT=<ID=GT,Number=1,Type=String,Description=\"GT\">\n"
                +"##FORMAT=<ID=DS,Number=1,Type=Float,Description=\"DS\">\n"
                +"#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\ts1\ts2\ts3\ts4\ts5\ts6\ts7\n"+rows);
        var opt=new HashMap<>(Map.of("vcf",input.toString(),"mac-source",source,"quality-field",quality));
        if(list!=null) opt.put("samples",Files.writeString(temp.resolve("list"),list).toString());
        Path out=Files.createTempDirectory(temp,"out");
        MichiganImputationMac.run(opt,out,new HashMap<>(),new ArrayList<>());
        return out;
    }
    @Test void usesReferenceMinorCountAndDropsStaleInfo() throws Exception {
        String[] calls={"0|1:1","0|1:1","0|1:1","0|1:1","0|1:1","0|1:1","1|1:2"};
        Path out=run("gt",row(1,"C","R2=0.3000000001;AC=500;OTHER=legacy",calls)
                +row(2,"C","R2=0.3",calls),null,"R2");
        String vcf=Files.readString(out.resolve("filtered.vcf"));
        assertTrue(vcf.contains("AC=8;AN=14;AF=0.5714285714285714;NS=7"));
        assertTrue(vcf.contains("MICH_ALT_SUM=8;MICH_AN=14;MICH_MAC=6"));
        assertFalse(vcf.contains("OTHER=legacy"));assertFalse(vcf.contains("rs2\t"));
        assertTrue(Files.readString(out.resolve("sites.tsv")).contains("quality_le_0.3"));
    }
    @Test void subsetPrecedesStrictMacAndUsesInputSampleOrder() throws Exception {
        String r=row(1,"C","R2=1","0|1:1","0|1:1","0|1:1","0|1:1","0|1:1","0|1:1","1|1:2");
        Path out=run("gt",r,"s5\ns3\ns1\ns4\ns2\n","R2");
        String v=Files.readString(out.resolve("filtered.vcf"));
        assertTrue(v.contains("FORMAT\ts1\ts2\ts3\ts4\ts5"));
        assertFalse(v.contains("rs1\t"));assertTrue(Files.readString(out.resolve("sites.tsv")).contains("mac_le_5"));
    }
    @Test void printedDosagePrecisionAndPartiallyMissingPloidy() throws Exception {
        String r=row(1,"C","MACH=0.4","./.:1","0|0:1","0|0:1","0|0:1","0|0:1","0|.:0.00000000001",".:1");
        Path out=run("ds",r,null,"MACH");
        String v=Files.readString(out.resolve("filtered.vcf"));
        assertTrue(v.contains("AC=0;AN=9;AF=0;NS=5;MICH_ALT_SUM=5.00000000001;MICH_AN=12;MICH_MAC=5.00000000001"));
        assertTrue(Files.readString(out.resolve("summary.tsv")).contains("dosages_omitted_unknown_ploidy\t1"));
    }
    @Test void handlesHaploidAndPolyploidGt() throws Exception {
        String r=row(1,"C","R2=1","1:1","0:0","0|0|1:1","0|1|1:2","0|1:1","0|1:1",".:.");
        Path out=run("ds",r,null,"R2");
        assertTrue(Files.readString(out.resolve("filtered.vcf")).contains("MICH_ALT_SUM=6;MICH_AN=12;MICH_MAC=6"));
    }
    @Test void reportsUnassessedAndUnsupportedReasons() throws Exception {
        String[] calls=Collections.nCopies(7,".:.").toArray(String[]::new);
        Path out=run("gt",row(1,"C,G","R2=1",calls)+row(2,"C","R2=.",calls),null,"R2");
        String reasons=Files.readString(out.resolve("sites.tsv"));
        assertTrue(reasons.contains("unsupported_alleles"));assertTrue(reasons.contains("missing_quality+no_usable_calls"));
    }
    @Test void rejectsMalformedDosageAndUnknownSample() {
        String r=row(1,"C","R2=1","0|0:2.1",".:.","0:0",".:.",".:.",".:.",".:.");
        assertTrue(assertThrows(IOException.class,()->run("ds",r,null,"R2")).getMessage().contains("ploidy"));
        assertTrue(assertThrows(IOException.class,()->run("gt",r,"absent\n","R2")).getMessage().contains("absent"));
    }
}
