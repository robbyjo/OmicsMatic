package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.*;
import java.util.*;
import static org.jlinalg.cli.NextflowFiles.*;
/** Full original BWA index and every original SAM/duplicate row. */
public final class JuicerCompleteAlignmentAudit {
    private JuicerCompleteAlignmentAudit(){ }
    public static void main(String[] args)throws Exception {
        if(args.length!=6)throw new IOException("Complete original FASTA, R1, R2, SAM, aligned directory and NEW report directory required");
        Path fasta=Path.of(args[0]),aligned=Path.of(args[4]),out=Files.createDirectory(Path.of(args[5]));Runnable check=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("Full original alignment audit interrupted");};
        var c=new HicProRequest.Capacity(100000000000L,500000000000L,16000000,10000000,100000000,100000000,20000000,200000000000L,100000);
        var reference=JuicerIndexAudit.audit(fasta,fasta,new JuicerIndexAudit.Limits(c.fileBytes(),c.decodedBytes(),c.lineBytes(),100000000000L,1000000,10000000),check);
        writeJson(out.resolve("whole-reference-index.json"),reference.report());
        var limits=new BwaMem2Fastq.Limits(c.fileBytes(),c.decodedBytes(),c.lineBytes(),1000000,20000000,100000000000L);
        var sam=JuicerSamAudit.audit(Path.of(args[3]),Path.of(args[1]),Path.of(args[2]),fasta,reference,limits,new JuicerSamAudit.Limits(c.fileBytes(),c.decodedBytes(),c.lineBytes(),20000000),new JuicerSamAudit.Settings(false),check);
        writeJson(out.resolve("whole-original-sam.json"),sam);
        var dedup=JuicerDedupAudit.audit(aligned.resolve("merged_sort.txt"),aligned.resolve("merged_nodups.txt"),aligned.resolve("dups.txt"),aligned.resolve("opt_dups.txt"),false,c,check);
        writeJson(out.resolve("whole-original-dedup.json"),dedup);System.out.println(NextflowJson.json(Map.of("reference_bases",reference.bases(),"SAM",sam,"dedup",dedup)));
    }
}
