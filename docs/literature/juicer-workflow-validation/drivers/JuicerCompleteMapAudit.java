package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.*;
import static org.jlinalg.cli.NextflowFiles.*;
/** Entire original contact populations, references, all encoded grids and vectors. */
public final class JuicerCompleteMapAudit {
    private JuicerCompleteMapAudit(){ }
    public static void main(String[] args)throws Exception {
        if(args.length!=6)throw new IOException("Complete contacts, map, FASTA, chrom sizes, MAPQ and NEW reports required");
        var c=new HicProRequest.Capacity(100000000000L,500000000000L,16000000,10000000,100000000,100000000,20000000,200000000000L,100000);
        Runnable check=()->{if(Thread.currentThread().isInterrupted())throw new java.util.concurrent.CancellationException("Entire audit interrupted");};
        var reference=HicProData.reference(Path.of(args[2]),Path.of(args[3]),c,check);
        var report=JuicerMapsAudit.audit(Path.of(args[0]),Path.of(args[1]),reference.sizes(),Integer.parseInt(args[4]),c,Path.of(args[5]),check);
        System.out.println(NextflowJson.json(report));
    }
}
