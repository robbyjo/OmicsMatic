/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import htsjdk.samtools.*;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import org.junit.jupiter.api.Test;
import org.junit.jupiter.api.io.TempDir;
import static org.junit.jupiter.api.Assertions.*;

class HornetRemapFilterTest {
    @TempDir Path work;
    static final String HEADER="@HD\tVN:1.6\tSO:unsorted\n@SQ\tSN:chrA\tLN:500\n@SQ\tSN:chrB\tLN:500\n";
    static String row(String name,int flag,String chr,int start,String cigar) {
        return String.join("\t",name,""+flag,chr,""+start,"60",cigar,"*","0","0","ACGTA","ABCDE","ZZ:Z:original")+"\n";
    }
    private Path sam(String file,String records) throws IOException {
        return Files.writeString(work.resolve(file+".sam"),HEADER+records);
    }
    record Run(List<String> names,List<String> warnings) {}
    private Run filter(String name,String originals,String remapped,Map<String,String> settings) throws IOException {
        Path out=Files.createDirectory(work.resolve(name));var warnings=new ArrayList<String>();
        var opts=new HashMap<>(settings);
        opts.put("to-remap",sam(name+".original",originals).toString());
        opts.put("remapped",sam(name+".aligned",remapped).toString());
        HornetRemapFilter.run(opts,out,new HashMap<>(),warnings);
        var names=new ArrayList<String>();
        try(var in=SamReaderFactory.makeDefault().validationStringency(ValidationStringency.SILENT).open(out.resolve("remap.keep.bam"))) {
            for (var r:in) {
                assertEquals("original",r.getStringAttribute("ZZ"));
                names.add(r.getReadName());
            }
        }
        return new Run(names,warnings);
    }
    static String orig(String... names) {
        var rows=new StringBuilder();
        for (String n:names) rows.append(row(n,0,"chrA",12,"5M"));
        return rows.toString();
    }
    @Test void singleEndSourceAdvanceIsVisibleAndOneRecordIsSelectable() throws Exception {
        String o=orig("A","B","C","D"),a=row("1:chrA:9:9:1",0,"chrA",11,"5M")
                +row("2:chrA:9:9:1",0,"chrA",10,"5M")+row("3:chrA:9:9:1",0,"chrA",10,"5M");
        var source=filter("source",o,a,Map.of());
        assertEquals(List.of("C","D"),source.names());
        assertTrue(source.warnings().stream().anyMatch(v->v.contains("one-record")));
        var fixed=filter("one",o,a,Map.of("single-end-policy","one-record"));
        assertEquals(List.of("B","C"),fixed.names());
        assertTrue(fixed.warnings().isEmpty());
    }
    @Test void pairedModeChoosesEncodedPositionsByStrandAndReturnsOriginalMates() throws Exception {
        String o=row("original",99,"chrA",10,"5M")+row("original",147,"chrA",30,"5M");
        String id="1:chrA:9:29:1";
        String a=row(id,0,"chrA",10,"1S4M")+row(id,16,"chrA",30,"2M10N3M");
        assertEquals(List.of("original","original"),filter("paired",o,a,Map.of("paired","true")).names());
        assertTrue(filter("moved",o,a.replace("\t30\t60","\t10\t60"),Map.of("paired","true")).names().isEmpty());
    }
    @Test void countAndCigarRulesMatchEvenForSecondaryOrAdditionalAlignments() throws Exception {
        String id="1:chrA:9:9:2";
        String a=row(id,0,"chrA",10,"5M")+row(id,256,"chrA",10,"1S4M")+row(id,0,"chrB",10,"5M");
        var run=filter("extra",orig("keep"),a,Map.of());
        assertEquals(List.of("keep"),run.names());
        assertTrue(run.warnings().stream().anyMatch(v->v.contains("extra alignment")));
        for (String cigar:List.of("2M1I2M","2M1D3M","5=","5X","1H5M"))
            assertTrue(filter("reject"+cigar.replace('=','E'),orig("single"),row("1:chrA:9:1",0,"chrA",10,cigar),Map.of()).names().isEmpty());
    }
    @Test void missingRemapIdsAreRejectedAndNameOrderIsEnforced() throws Exception {
        var run=filter("gap",orig("one","two","three"),row("3:chrA:9:1",0,"chrA",10,"5M"),Map.of("single-end-policy","one-record"));
        assertEquals(List.of("three"),run.names());
        String a=row("2:chrA:9:9:1",0,"chrA",10,"5M")+row("1:chrA:9:9:1",0,"chrA",10,"5M");
        assertTrue(assertThrows(IOException.class,()->filter("unsorted",orig("one","two"),a,Map.of())).getMessage().contains("sort -n"));
    }
    @Test void placedUnmappedMateWithEmptyCigarMatchesTheOriginalPredicate() throws Exception {
        String id="1:chrA:9:29:1";
        var placed=filter("placed",orig("A"),row(id,133,"chrA",10,"*"),Map.of());
        assertEquals(List.of("A"),placed.names());
        assertTrue(placed.warnings().stream().anyMatch(x->x.contains("CIGAR *")));
        var unplaced=filter("unplaced",orig("A"),row(id,133,"*",0,"*"),Map.of());
        assertTrue(unplaced.names().isEmpty());
        assertTrue(unplaced.warnings().isEmpty());
    }
    @Test void emptyAndMalformedInputsReportFailures() throws Exception {
        assertThrows(IOException.class,()->filter("empty","",row("1:chrA:9:9:1",0,"chrA",10,"5M"),Map.of()));
        assertThrows(IOException.class,()->filter("no-remaps",orig("x"),"",Map.of()));
        assertThrows(IOException.class,()->filter("bad",orig("x"),row("bad",0,"chrA",10,"5M"),Map.of()));
        assertThrows(IOException.class,()->filter("mate",orig("x"),row("1:chrA:9:9:1",0,"chrA",10,"5M").repeat(2),Map.of("paired","true")));
    }
}
