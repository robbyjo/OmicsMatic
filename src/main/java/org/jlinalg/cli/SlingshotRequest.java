/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.singlecell.SlingshotGeometry;
import static org.jlinalg.cli.NextflowFiles.*;

/** Explicit whole-embedding, unchanged upstream lineage/curve request. */
final class SlingshotRequest {
    private SlingshotRequest(){ }
    static Path path(Object x)throws IOException {String value=text(x);if(value.isBlank())throw new IOException("Absolute Slingshot path required");Path p=Path.of(value);if(!p.isAbsolute()||!p.normalize().equals(p))throw new IOException("Canonical absolute Slingshot path required");return p;}
    static Map<?,?> read(Path p)throws IOException {var d=object(json(p,4_194_304));validate(d);return d;}
    static void validate(Map<?,?> d)throws IOException {
        keys(d,"schema_version","operation","edition","runtime_binding","embedding_labels_rds","start_clusters","end_clusters","distance_method","omega","omega_scale","maximum_iterations","convergence_threshold","random_seed","maximum_numeric_bytes","maximum_products","process_limits");integer(d.get("schema_version"),1,1);
        if(!"LINEAGES_CURVES".equals(text(d.get("operation"))))throw new IOException("Explicit LINEAGES_CURVES operation required");
        if(!"2.10.0".equals(text(d.get("edition"))))throw new NextflowProcess.Unavailable("Unqualified Slingshot edition; export setup and skip dependent analysis");
        MiloRequest.unixFile(d.get("runtime_binding"));MiloRequest.unixFile(d.get("embedding_labels_rds"));
        for(String key:List.of("start_clusters","end_clusters")){var names=strings(d.get(key));var seen=new HashSet<String>();for(String s:names)if(s.isEmpty()||s.length()>1024||s.equals("-1")||!seen.add(s))throw new IOException("Explicit unique valid root/end clusters required; no identifier repairs");}
        if(!Set.of("slingshot","simple","scaled.diag","scaled.full").contains(text(d.get("distance_method"))))throw new NextflowProcess.Unavailable("Unqualified distance mode; MNN and median-center modes require separate qualification");
        Object omega=d.get("omega");if(!(omega instanceof Boolean)){double v=CellTypistRequest.number(omega);if(!(v>0))throw new IOException("omega must be boolean or a finite positive explicit outgroup distance");}
        if(!(CellTypistRequest.number(d.get("omega_scale"))>0))throw new IOException("Positive original omega_scale required");
        integer(d.get("maximum_iterations"),1,50);double threshold=CellTypistRequest.number(d.get("convergence_threshold"));if(!(threshold>0&&threshold<=1))throw new IOException("Explicit positive convergence threshold <=1 required");integer(d.get("random_seed"),0,Integer.MAX_VALUE);nativeLimits(d);limits(d);
    }
    static SlingshotGeometry.Limits nativeLimits(Map<?,?> d)throws IOException {return new SlingshotGeometry.Limits(1_000_000,10_000,256,integer(d.get("maximum_numeric_bytes"),8,1_000_000_000),integer(d.get("maximum_products"),1,Long.MAX_VALUE));}
    static NextflowProcess.Limits limits(Map<?,?> d)throws IOException {return CellTypistRequest.limits(d);}
}
