package org.jlinalg.cli;
import java.io.IOException;
import java.nio.file.*;
/** Complete original AWK decision comparison, including every representative and full row. */
public final class JuicerDedupReferenceAudit {
    private JuicerDedupReferenceAudit(){ }
    public static void main(String[] args)throws Exception {
        if(args.length!=6)throw new IOException("Sorted original input, unique, PCR, optical, exact flag, and NEW JSON required");
        var c=new HicProRequest.Capacity(100000000,100000000,1000000,100000,100000,100000,1000000,1000000000,10000);
        var report=JuicerDedupAudit.audit(Path.of(args[0]),Path.of(args[1]),Path.of(args[2]),Path.of(args[3]),Boolean.parseBoolean(args[4]),c,()->{});NextflowFiles.writeJson(Path.of(args[5]),report);System.out.println(NextflowJson.json(report));
    }
}
