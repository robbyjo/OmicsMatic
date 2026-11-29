/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.singlecell.MiloNeighborhoods;
import static org.jlinalg.cli.NextflowFiles.*;

/** Explicit full-population, fixed-effect original Milo request. */
final class MiloRequest {
    private MiloRequest(){ }
    static Path path(Object x)throws IOException {String value=text(x);if(value.isBlank())throw new IOException("Absolute Milo path required");Path p=Path.of(value);if(!p.isAbsolute()||!p.normalize().equals(p))throw new IOException("Canonical absolute Milo path required");return p;}
    static Map<?,?> read(Path p)throws IOException {var d=object(json(p,4_194_304));validate(d);return d;}
    static void validate(Map<?,?> d)throws IOException {
        keys(d,"schema_version","operation","edition","runtime_binding","sce_rds","sample_column","annotation_column","design_formula","model_contrast","embedding_mode","embedding_name","dimensions","neighbors","proportion","refined","random_seed","run_umap","maximum_numeric_bytes","maximum_products","process_limits");integer(d.get("schema_version"),1,1);
        if(!Set.of("GRAPH_DA","GRAPH_DA_MARKERS").contains(text(d.get("operation"))))throw new IOException("Explicit GRAPH_DA or GRAPH_DA_MARKERS required");
        if(!Set.of("1.8.1","2.0.0").contains(text(d.get("edition"))))throw new NextflowProcess.Unavailable("Unqualified Milo edition; skip dependent analysis and export setup");
        unixFile(d.get("runtime_binding"));unixFile(d.get("sce_rds"));
        for(String n:List.of("sample_column","annotation_column","embedding_name"))if(!text(d.get(n)).matches("[A-Za-z][A-Za-z0-9_.]{0,127}"))throw new IOException("Explicit safe original metadata/embedding column required: "+n);
        if(!text(d.get("design_formula")).matches("~\\s*[A-Za-z][A-Za-z0-9_.]*(\\s*\\+\\s*[A-Za-z][A-Za-z0-9_.]*)*"))throw new NextflowProcess.Unavailable("Only explicit additive fixed-effect Milo formulae are qualified; no inferred design or GLMM");
        String contrast=text(d.get("model_contrast"));if(contrast.length()>1024||!contrast.matches("[A-Za-z0-9_.+*/() -]*")||contrast.matches("(?s).*[A-Za-z0-9_.]\\s*\\(.*"))throw new IOException("Invalid explicit original arithmetic model contrast; function calls are forbidden");
        if(!Set.of("PCA","EXISTING").contains(text(d.get("embedding_mode"))))throw new IOException("Explicit original PCA or EXISTING embedding required");
        if(text(d.get("embedding_mode")).equals("PCA")&&!text(d.get("embedding_name")).equals("PCA"))throw new IOException("Original runPCA output must explicitly be named PCA");
        integer(d.get("dimensions"),2,10000);integer(d.get("neighbors"),1,10000);integer(d.get("random_seed"),0,Integer.MAX_VALUE);
        double prop=CellTypistRequest.number(d.get("proportion"));if(!(prop>0&&prop<=1))throw new IOException("Centre-sampling proportion must be in(0,1]");
        CellTypistRequest.bool(d.get("refined"));CellTypistRequest.bool(d.get("run_umap"));nativeLimits(d);limits(d);
    }
    static MiloNeighborhoods.Limits nativeLimits(Map<?,?> d)throws IOException {return new MiloNeighborhoods.Limits(1_000_000,1_000_000,1_000_000,100_000_000,integer(d.get("maximum_numeric_bytes"),8,1_000_000_000),integer(d.get("maximum_products"),1,Long.MAX_VALUE));}
    // Saved Linux requests must remain readable by native verification on Windows.
    static void unixFile(Object value)throws IOException {String p=text(value);if(!p.startsWith("/")||p.endsWith("/")||p.contains("\\")||p.indexOf('\0')>=0)throw new IOException("Canonical original Linux file path required");for(String part:p.substring(1).split("/",-1))if(part.isEmpty()||part.equals(".")||part.equals(".."))throw new IOException("Canonical original Linux path components required");}
    static NextflowProcess.Limits limits(Map<?,?> d)throws IOException {return CellTypistRequest.limits(d);}
}
