/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.nio.file.Path;
import java.util.*;
import org.jlinalg.sequence.Yap168ReadSplitter;
import static org.jlinalg.cli.NextflowFiles.*;

/** Explicit complete demultiplexed-cell cohort for deposited YAP mapping roles. */
final class Yap168Request {
    private Yap168Request() { }
    enum Mode { SNMC_ONE_PASS, SNM3C_TWO_PASS }
    record Cell(String id,Path read1,Path read2) { }
    record Trim(String adapter,long left,long right) { }
    record Limits(long wall,int cells,long reads,long fragments,long alignments,long allcRows,long contacts,
            long fileBytes,long inputBytes,long decodedFastqBytes,long contigBases,int characters,int picardHeapMb,
            NextflowProcess.Limits process) { }
    record Request(Mode mode,String engineBasis,String bismark,String aligner,Path bismarkBinding,
            Path yapBinding,Path reference,Path chromosomeSizes,List<Cell> cells,Trim read1,Trim read2,
            Yap168ReadSplitter.Parameters split,int upstream,int downstream,int compression,long gap,Limits limits) {
        Request { cells=List.copyOf(cells); }
        boolean twoPass(){return mode==Mode.SNM3C_TWO_PASS;}
    }
    private static Path path(Object value)throws IOException{return BismarkMappingRequest.path(value);}
    private static Trim trim(Object value)throws IOException {
        var d=object(value);keys(d,"adapter","left_cut","right_cut");return new Trim(BismarkMappingRequest.label(d.get("adapter")),integer(d.get("left_cut"),0,100000000),integer(d.get("right_cut"),0,100000000));
    }
    static Request parse(Map<?,?> d)throws IOException {
        keys(d,"schema_version","profile","mode","engine_basis","bismark_release_tag","aligner_profile","bismark_runtime_binding","yap_runtime_binding","reference_fasta","chromosome_sizes","cells","trimming","splitting","methylation","contacts","deduplication","read_names","limits");
        integer(d.get("schema_version"),1,1);if(!text(d.get("profile")).equals("CEMBA_DATA_1_6_8_MAPPING"))throw new IOException("Require exact CEMBA_DATA_1_6_8_MAPPING profile");
        Mode mode;try{mode=Mode.valueOf(text(d.get("mode")));}catch(IllegalArgumentException bad){throw new IOException("Require explicit SNMC_ONE_PASS or SNM3C_TWO_PASS",bad);}
        String basis=text(d.get("engine_basis")),bismark=text(d.get("bismark_release_tag")),aligner=text(d.get("aligner_profile"));
        if(!Set.of("DEPOSITED_TEMPLATE","METHODS_BOWTIE2").contains(basis))throw new IOException("Declare DEPOSITED_TEMPLATE or METHODS_BOWTIE2; the two-pass source and Methods disagree about the aligner");
        if(!Set.of("0.20.0","0.20.1").contains(bismark))throw new NextflowProcess.Unavailable("This YAP profile requires an explicit original0.20 tag; paper0.20 does not identify the patch");
        String expected=mode==Mode.SNM3C_TWO_PASS&&basis.equals("DEPOSITED_TEMPLATE")?"bowtie-1.3.1":"bowtie2-2.3.0";
        if(!aligner.equals(expected))throw new IOException("Selected engine basis requires "+expected+"; no implicit Bowtie1/Bowtie2 substitution");
        if(!text(d.get("deduplication")).equals("PICARD_PER_END_AFTER_MAPQ10")||!text(d.get("read_names")).equals("PRESERVE_LITERAL_YAP_SOURCE"))throw new IOException("Require source per-end Picard deduplication and unchanged literal read names");
        var t=object(d.get("trimming"));keys(t,"read1","read2");Trim read1=trim(t.get("read1")),read2=trim(t.get("read2"));
        Yap168ReadSplitter.Parameters split=null;long gap=0;
        if(mode==Mode.SNM3C_TWO_PASS) {
            var s=object(d.get("splitting"));keys(s,"trim_b","size_l","size_r","size_m");
            split=new Yap168ReadSplitter.Parameters(integer(s.get("trim_b"),Long.MIN_VALUE,Long.MAX_VALUE),integer(s.get("size_l"),Long.MIN_VALUE,Long.MAX_VALUE),integer(s.get("size_r"),Long.MIN_VALUE,Long.MAX_VALUE),integer(s.get("size_m"),Long.MIN_VALUE,Long.MAX_VALUE));
            var c=object(d.get("contacts"));keys(c,"min_gap","keep_source_split_tables");gap=integer(c.get("min_gap"),Long.MIN_VALUE,Long.MAX_VALUE);
            if(!Boolean.TRUE.equals(c.get("keep_source_split_tables")))throw new IOException("Declare keep_source_split_tables:true to retain complete original contact witnesses; no source identifier/anchor repair");
        }else if(d.get("splitting")!=null||d.get("contacts")!=null)throw new IOException("One-pass snmC requires explicit splitting:null and contacts:null");
        var m=object(d.get("methylation"));keys(m,"num_upstr_bases","num_downstr_bases","compress_level");
        int up=(int)integer(m.get("num_upstr_bases"),0,64),down=(int)integer(m.get("num_downstr_bases"),0,64),compression=(int)integer(m.get("compress_level"),0,9);
        var l=object(d.get("limits"));keys(l,"cohort_wall_ms","maximum_cells","reads_per_end","split_fragments_per_end","alignment_records","allc_rows","contact_rows","file_bytes","total_input_bytes","decoded_fastq_bytes","contig_bases","record_characters","picard_heap_mb","process");
        var limits=new Limits(integer(l.get("cohort_wall_ms"),1,604800000),(int)integer(l.get("maximum_cells"),1,10000),integer(l.get("reads_per_end"),0,Long.MAX_VALUE),integer(l.get("split_fragments_per_end"),0,Long.MAX_VALUE),integer(l.get("alignment_records"),0,Long.MAX_VALUE),integer(l.get("allc_rows"),0,Long.MAX_VALUE),integer(l.get("contact_rows"),0,Long.MAX_VALUE),integer(l.get("file_bytes"),1,1000000000000L),integer(l.get("total_input_bytes"),1,1000000000000L),integer(l.get("decoded_fastq_bytes"),0,1000000000000L),integer(l.get("contig_bases"),1,Integer.MAX_VALUE),(int)integer(l.get("record_characters"),1,100000000),(int)integer(l.get("picard_heap_mb"),128,262144),BismarkMappingRequest.process(l.get("process")));
        var cells=new ArrayList<Cell>();var names=new HashSet<String>();
        for(Object row:list(d.get("cells"))) {
            if(cells.size()==limits.cells)throw new IOException("Complete cell cohort exceeds declared capacity");
            var c=object(row);keys(c,"id","read1","read2");String id=BismarkMappingRequest.label(c.get("id"));if(!names.add(id))throw new IOException("Duplicate literal cell ID");cells.add(new Cell(id,path(c.get("read1")),path(c.get("read2"))));
        }
        if(cells.isEmpty())throw new IOException("Require the complete nonempty declared cell cohort");
        return new Request(mode,basis,bismark,aligner,path(d.get("bismark_runtime_binding")),path(d.get("yap_runtime_binding")),path(d.get("reference_fasta")),path(d.get("chromosome_sizes")),cells,read1,read2,split,up,down,compression,gap,limits);
    }
}
