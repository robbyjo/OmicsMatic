/* Copyright (C) 2026 JLinAlg contributors; SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;
import java.io.*;
import java.nio.*;
import java.nio.file.*;
import java.util.*;
import org.jlinalg.singlecell.SlingshotGeometry;
import static org.jlinalg.singlecell.SlingshotGeometry.*;
import static org.jlinalg.cli.NextflowFiles.*;

/** Whole geometry, structural assignments and original-rule convergence audit.
 * Graph and spline fitting remain original R operations. */
final class SlingshotAudit {
    private final Limits limits;private final Runnable check;private final long max;private double maximumError;
    private SlingshotAudit(Limits l,Runnable c){limits=l;check=c;max=l.maximumNumericBytes();}
    static Map<String,Object> run(Path bundle,Map<?,?> request,Runnable check)throws IOException {return new SlingshotAudit(SlingshotRequest.nativeLimits(request),check).audit(bundle,request);}
    double[] data(Path root,String name,Object spec,long...shape)throws IOException {return CellTypistAudit.data(root.resolve(name),spec,max,check,shape);}
    void close(double[] expected,double[] actual,String label)throws IOException {
        if(expected.length!=actual.length)throw new IOException("Whole Slingshot "+label+" population differs");
        for(int i=0;i<expected.length;i++){if((i&4095)==0)check.run();double e=Math.abs(expected[i]-actual[i]);maximumError=Math.max(maximumError,e);if(!Double.isFinite(actual[i])||e>2e-9+Math.abs(expected[i])*2e-9)throw new IOException("Original Slingshot "+label+" differs at whole matrix entry "+i);}
    }
    record State(double[] raw,double[] weights,double[] distances,Map<?,?> metadata){ }
    void rank(Path file,double[] weights,int n,int l)throws IOException {
        double expected=rankNormalizer(weights,n,l,limits);var diagnostic=object(json(file,4_194_304));if(!Boolean.TRUE.equals(diagnostic.get("finite_global_ranking"))||integer(diagnostic.get("nonfinite_probability_values"),0,Long.MAX_VALUE)!=0||!list(diagnostic.get("zero_lineage_mass_rows_1based")).isEmpty())throw new IOException("Original global weight-rank normalizer is nonfinite; no complete result");close(new double[]{CellTypistRequest.number(diagnostic.get("global_normalizer"))},new double[]{expected},"global weight-rank normalizer");
    }
    State state(Path root,int n,int p,int l)throws IOException {
        var md=object(json(root.resolve("metadata.json"),67_108_864));if(integer(md.get("cells"),1,1_000_000)!=n||integer(md.get("dimensions"),1,256)!=p||integer(md.get("lineages"),1,10_000)!=l||!Boolean.TRUE.equals(md.get("all_original_cells_retained")))throw new IOException("Complete Slingshot curve population differs");
        var f=object(md.get("fields"));keys(f,"raw_pseudotimes","default_pseudotimes","weights","distances");
        double[] raw=data(root,"raw-pseudotimes.f64",f.get("raw_pseudotimes"),n,l),w=data(root,"weights.f64",f.get("weights"),n,l),d=data(root,"distances.f64",f.get("distances"),n,l);
        var assignment=assignments(raw,w,n,l,limits);typedPseudotimes(root.resolve("default-pseudotimes.f64"),f.get("default_pseudotimes"),assignment,n,l);
        if(integer(md.get("structural_missing_pseudotimes"),0,raw.length)!=assignment.missing().cardinality())throw new IOException("Original structural pseudotime mask count differs");
        var curves=list(md.get("curves"));if(curves.size()!=l)throw new IOException("Whole original curve roster differs");
        for(int j=0;j<l;j++){
            var c=object(curves.get(j));keys(c,"projections","order","lambda","weights","distances","total_distance");Path sub=root.resolve("curve-"+(j+1));
            int projections=(int)integer(list(object(c.get("projections")).get("shape")).get(0),1,1_000_000);data(sub,"projections.f64",c.get("projections"),projections,p);double[] order=data(sub,"order.f64",c.get("order"),projections),lambda=data(sub,"lambda.f64",c.get("lambda"),n),weights=data(sub,"weights.f64",c.get("weights"),n),distances=data(sub,"distances.f64",c.get("distances"),n);
            BitSet seen=new BitSet(projections);for(double v:order){if(v!=Math.rint(v)||v<1||v>projections||seen.get((int)v-1))throw new IOException("Original curve order is not a complete permutation");seen.set((int)v-1);}
            for(int i=0;i<n;i++)if(Double.doubleToRawLongBits(lambda[i])!=Double.doubleToRawLongBits(raw[i*l+j])||Double.doubleToRawLongBits(weights[i])!=Double.doubleToRawLongBits(w[i*l+j])||Double.doubleToRawLongBits(distances[i])!=Double.doubleToRawLongBits(d[i*l+j]))throw new IOException("Complete curve lambda/weight/distance getters differ");
            double total=CellTypistRequest.number(c.get("total_distance"));if(total<0)throw new IOException("Negative original total projection distance");
        }
        return new State(raw,w,d,md);
    }
    void typedPseudotimes(Path path,Object spec,Assignment a,int n,int l)throws IOException {
        var d=object(spec);keys(d,"shape","storage","identity");if(!"R_NA_OR_FINITE_FLOAT64_LE".equals(d.get("storage")))throw new IOException("Typed original pseudotime storage differs");var shape=list(d.get("shape"));if(shape.size()!=2||integer(shape.get(0),1,n)!=n||integer(shape.get(1),1,l)!=l)throw new IOException("Typed original pseudotime shape differs");
        long bytes=Math.multiplyExact(Math.multiplyExact((long)n,l),8);Pin wanted=fingerprint(d.get("identity"),max);if(wanted.bytes()!=bytes||!pin(path,max,check).equals(wanted))throw new IOException("Original typed pseudotime file differs");
        var missing=a.missing();double[] raw=a.rawPseudotimes();try(var in=Files.newInputStream(path)){
            byte[] block=new byte[65536];int offset=0;while(offset<raw.length){check.run();int size=Math.min(block.length,(raw.length-offset)*8);if(in.readNBytes(block,0,size)!=size)throw new EOFException("Incomplete typed original pseudotimes");var buffer=ByteBuffer.wrap(block,0,size).order(ByteOrder.LITTLE_ENDIAN);for(int j=0;j<size/8;j++){
                long bits=buffer.getLong();if(missing.get(offset)){if(bits!=0x7ff00000000007a2L)throw new IOException("Expected original R NA_REAL structural payload; no arbitrary NaN admission");}else if(bits!=Double.doubleToRawLongBits(raw[offset]))throw new IOException("Finite default pseudotime differs from original unmasked lambda");offset++;
            }}if(in.read()!=-1)throw new IOException("Trailing typed original pseudotime bytes");
        }if(!pin(path,max,check).equals(wanted))throw new IOException("Original typed pseudotimes changed during read");
    }
    Map<String,Object> audit(Path bundle,Map<?,?> request)throws IOException {
        Path source=bundle.resolve("source"),root=source.resolve("geometry");var md=object(json(root.resolve("metadata.json"),67_108_864));var cells=strings(md.get("cells"));var dimensions=strings(md.get("dimensions"));var clusters=strings(md.get("clusters"));int n=cells.size(),p=dimensions.size(),k=clusters.size();
        if(new HashSet<>(cells).size()!=n||new HashSet<>(dimensions).size()!=p)throw new IOException("Missing/duplicate original cell/dimension identifiers");var f=object(md.get("fields"));
        double[] embedding=data(root,"embedding.f64",f.get("embedding"),n,p),memberships=data(root,"memberships.f64",f.get("memberships"),n,k);var membership=new Membership(n,clusters,memberships,limits);
        Distance mode;try{mode=Distance.valueOf(text(md.get("effective_native_distance_mode")));}catch(IllegalArgumentException e){throw new IOException("Unknown original geometry mode",e);}
        if(!request.get("distance_method").equals(md.get("requested_distance_method")))throw new IOException("Original requested geometry mode differs");
        var geometry=geometry(embedding,p,membership,mode,limits,()->{check.run();return false;});close(data(root,"mst-centers.f64",f.get("mst_centers"),k,p),geometry.mstCenters(),"MST centers");close(data(root,"curve-centers.f64",f.get("curve_centers"),k,p),geometry.curveCenters(),"curve centers");close(data(root,"raw-distances.f64",f.get("raw_distances"),k,k),geometry.rawDistances(),"raw cluster distances");close(data(root,"distances.f64",f.get("distances"),k,k),geometry.distances(),"positive floor cluster distances");
        double originalFloor=CellTypistRequest.number(md.get("positive_distance_floor"));if(Math.abs(originalFloor-geometry.positiveDistanceFloor())>2e-9*Math.abs(originalFloor)+128*Math.ulp(originalFloor))throw new IOException("Original positive distance floor differs");
        var selected=list(md.get("assigned_cell_indices_1based"));int[] assigned=geometry.assignedCells();if(selected.size()!=assigned.length)throw new IOException("Original assigned-cell population differs");for(int i=0;i<assigned.length;i++)if(integer(selected.get(i),1,n)!=assigned[i]+1)throw new IOException("Original assigned-cell order differs");
        var cov=list(md.get("covariances"));if(cov.size()!=(mode==Distance.SIMPLE||k==1?0:k))throw new IOException("Original covariance population differs");double[] covariance=geometry.covariances();for(int j=0;j<cov.size();j++)close(data(root,"covariance-"+(j+1)+".f64",cov.get(j),p,p),Arrays.copyOfRange(covariance,j*p*p,(j+1)*p*p),"cluster covariance");
        var paths=new ArrayList<List<String>>();for(var entry:object(md.get("lineages")).entrySet())paths.add(strings(entry.getValue()));int l=paths.size();double[] initial=data(root,"initial-lineage-weights.f64",f.get("initial_lineage_weights"),n,l);close(initial,lineageWeights(membership,paths,limits,()->{check.run();return false;}),"initial unnormalized lineage weights");
        rank(source.resolve("rank-initial.json"),initial,n,l);
        State primary=state(source.resolve("primary"),n,p,l);var convergence=object(json(source.resolve("convergence.json"),67_108_864));if(!"PASS_ORIGINAL_EXACT_CONVERGENCE_RULE".equals(convergence.get("status"))||!Boolean.FALSE.equals(convergence.get("original_default_smoother_fallback_needed")))throw new IOException("Original convergence or default-spline witness incomplete");
        var rows=list(convergence.get("rows"));int stop=(int)integer(convergence.get("first_proven_converged_iteration"),1,integer(request.get("maximum_iterations"),1,50));if(rows.size()!=stop+1)throw new IOException("Whole original prefix roster differs");double threshold=CellTypistRequest.number(request.get("convergence_threshold"));
        long wholeElements=Math.addExact(Math.multiplyExact((long)n,p),Math.addExact(Math.multiplyExact(3L*n,k),Math.addExact(Math.multiplyExact(12L*n,l),Math.addExact(Math.multiplyExact((long)k*p,p),Math.multiplyExact(2L*k,k)))));
        if(Math.multiplyExact(8,wholeElements)>max)throw new IOException("Whole geometry and rolling original-state audit exceeds declared numeric capacity; no prefix/subset is admitted");
        State previous=null,twoPrevious=null,converged=null;long splineCalls=0;
        for(int j=0;j<=stop;j++){
            check.run();var row=object(rows.get(j));if(integer(row.get("maximum_iterations"),0,50)!=j)throw new IOException("Original prefix order differs");State s=state(source.resolve("prefix-"+j),n,p,l);if(j==0){previous=s;continue;}
            double oldObjective=objective(previous.distances,j==1?initial:twoPrevious.weights),newObjective=objective(s.distances,previous.weights);close(new double[]{CellTypistRequest.number(row.get("old_objective")),CellTypistRequest.number(row.get("new_objective"))},new double[]{oldObjective,newObjective},"prefix objectives");
            rank(source.resolve("rank-iteration-"+j+".json"),j==1?initial:twoPrevious.weights,n,l);
            boolean met=originalStopRule(oldObjective,newObjective,threshold);if(!Boolean.valueOf(met).equals(row.get("stop_rule_met"))||met!=(j==stop))throw new IOException("Original exact convergence rule or first stopping iteration differs");
            for(int lineage=1;lineage<=l;lineage++)for(int dimension=1;dimension<=p;dimension++){var diagnostic=object(json(source.resolve("spline-"+j+"-"+lineage+"-"+dimension+"-diagnostics.json"),4_194_304));if(diagnostic.get("error")!=null||!Boolean.FALSE.equals(diagnostic.get("numerical_warning")))throw new IOException("Original default spline needed a fallback or had a numerical warning");splineCalls++;}
            twoPrevious=previous;previous=s;if(j==stop)converged=s;
        }
        // All curve, projection, order and assignment fields of the first proven
        // converged prefix must exactly equal the complete primary source result.
        HicProBundle.same(primary.metadata,converged.metadata,"Original converged prefix differs from complete primary curve fields");
        var complete=object(json(source.resolve("COMPLETED.json"),4_194_304));if(!"PASS_COMPLETE_ORIGINAL_SLINGSHOT_LINEAGES_CURVES".equals(complete.get("status"))||integer(complete.get("cells"),1,n)!=n||integer(complete.get("lineages"),1,l)!=l||integer(complete.get("proven_convergence_iteration"),1,stop)!=stop)throw new IOException("Original requested result incomplete");
        return Map.ofEntries(Map.entry("status","PASS_COMPLETE_NATIVE_SLINGSHOT_GEOMETRY_ASSIGNMENT_CONVERGENCE_AUDIT"),Map.entry("edition",request.get("edition")),Map.entry("cells",n),Map.entry("dimensions",p),Map.entry("clusters",k),Map.entry("lineages",l),Map.entry("effective_distance_mode",mode.name()),Map.entry("first_proven_converged_iteration",stop),Map.entry("whole_original_prefixes",rows.size()),Map.entry("original_default_spline_replay_calls",splineCalls),Map.entry("structural_missing_pseudotimes",assignments(primary.raw,primary.weights,n,l,limits).missing().cardinality()),Map.entry("maximum_native_numeric_error",maximumError),Map.entry("independent_graph_or_spline_refit",false),Map.entry("independent_raw_RDS_or_plot_pixel_decode",false),Map.entry("whole_paper_reproduced",false),Map.entry("whole_goal_complete",false));
    }
}
