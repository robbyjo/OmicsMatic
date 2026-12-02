/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.IOException;
import java.io.PrintStream;
import java.io.StringReader;
import java.nio.file.Files;
import java.nio.file.Path;
import java.nio.file.StandardOpenOption;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import java.util.TreeMap;
import org.jlinalg.singlecell.ReferenceMarkerPanel;
import static org.jlinalg.cli.NextflowFiles.*;

/** Native exact membership against complete locked marker panels, without enrichment. */
public final class AzimuthMarkersCli {
    private AzimuthMarkersCli() { }
    private static final Pin TABLE=new Pin(196472,"34d6bf15b2978a8eb588709aa54309636a9804afb0d26266d2efa815724e1ec8");
    private static final String STATUS="COMPLETE_NATIVE_LOCKED_AZIMUTH_PORTAL_MARKER_MEMBERSHIP";
    private static final String ACTION="Missing permitted prepared panel: SKIP3/exit3; restore the exact GCS source snapshots and run exported marker_snapshot.py separately. "
        +"Changed/invalid data, integrity or process error: FAIL2/exit2; no completed prefix. Read WARNINGS.md/FAILURE.json and fix the cause using NEW output. "
        +"The complete current snapshot has125 classes/1246 marker rows across two references/five levels. Three original PBMC L3 lists contain9,9,8 markers; no genes are invented. "
        +"Exact case-sensitive gene membership preserves every selected marker row, including nonmatches/repeated genes. No alias repair, enrichment test, background universe or historical panel/release is inferred. "
        +"PBMC L2 has215 unique genes; that count alone does not establish historical list identity. Marker derivation, RNA/ATAC mapping, biological validation and whole-package functionality are outside this command. "
        +"Retain the actual producing JAR. Saved hashes establish integrity, not execution authentication.";
    private static final String HELP="java -cp omicsmatic.jar org.jlinalg.cli.AzimuthMarkersCli --panel markers.tsv --genes UNIQUE_LITERAL_GENES.txt --reference human_pbmc|human_liver --level celltype.l1|celltype.l2|celltype.l3 --out NEW\n"
        +"java -cp omicsmatic.jar org.jlinalg.cli.AzimuthMarkersCli --verify SAVED";
    public static void main(String[] args){System.exit(run(args,System.out,System.err));}
    public static int run(String[] args,PrintStream out,PrintStream err) {
        Path owned=null;boolean created=false;
        try {
            if(args.length==1&&args[0].equals("--help")){out.println(HELP+"\n"+ACTION);return 0;}
            if(args.length==2&&args[0].equals("--verify")){verify(Path.of(args[1]).toAbsolutePath().normalize());out.println("PASS_COMPLETE_NATIVE_MARKER_MEMBERSHIP");return 0;}
            var options=new java.util.HashMap<String,String>();if(args.length%2!=0)throw new IOException(HELP);
            for(int i=0;i<args.length;i+=2)if(options.put(args[i],args[i+1])!=null)throw new IOException("Duplicate option\n"+HELP);
            if(!options.keySet().equals(Set.of("--panel","--genes","--reference","--level","--out")))throw new IOException(HELP);
            Path panel=Path.of(options.get("--panel")).toAbsolutePath().normalize(),genes=Path.of(options.get("--genes")).toAbsolutePath().normalize();
            if(!Files.isRegularFile(panel)||!Files.isRegularFile(genes))throw new NextflowRuntime.Unavailable("Complete locked panel and literal unique gene list required");
            owned=Path.of(options.get("--out")).toAbsolutePath().normalize();directory(owned.getParent());
            for(Path source:List.of(panel,genes,producer()))if(owned.startsWith(source)||source.startsWith(owned))throw new IOException("NEW output must be disjoint from every input/executable");
            Pin originalGenes=pin(genes,16777216,()->{});
            if(!pin(panel,1048576,()->{}).equals(TABLE))throw new IOException("Complete locked source marker table differs");
            Files.createDirectory(owned);created=true;
            Files.writeString(owned.resolve("WARNINGS.md"),"# Marker warnings and required actions\n\n"+ACTION+'\n',StandardOpenOption.CREATE_NEW);
            Files.copy(panel,owned.resolve("markers.tsv"));Files.copy(genes,owned.resolve("genes.txt"));
            var request=Map.of("reference",options.get("--reference"),"annotation_level",options.get("--level"));writeJson(owned.resolve("request.json"),request);
            Files.writeString(owned.resolve("membership.tsv"),membership(owned,request),StandardOpenOption.CREATE_NEW);
            if(!pin(panel,1048576,()->{}).equals(TABLE)||!pin(genes,16777216,()->{}).equals(originalGenes))throw new IOException("Original input changed");
            writeJson(owned.resolve("COMPLETED.json"),Map.of("status",STATUS,"files",files(owned),"producing_jar",pin(producer(),1000000000,()->{}),
                "profile","complete-PBMC-liver-public-portal-marker-snapshot-20261202-v1","full_source_marker_rows",1246,"new_family_credit",0,"whole_goal_complete",false));
            verify(owned);out.println("Completed exact marker membership: "+owned);err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));return 0;
        }catch(Exception|LinkageError|OutOfMemoryError error) {
            int code=error instanceof NextflowRuntime.Unavailable?3:2;String status=code==3?"SKIP3_DEPENDENT_MARKER_ANALYSIS_SKIPPED":"FAIL2_NO_COMPLETE_MARKER_RESULT";
            err.println(status+": "+error+"\nREQUIRED ACTION: "+ACTION);
            if(created)try {
                Files.deleteIfExists(owned.resolve("COMPLETED.json"));writeJson(owned.resolve("FAILURE.json"),Map.of("status",status,"cause",error.toString(),"required_action",ACTION));
                Files.writeString(owned.resolve("WARNINGS.md"),"\n\n"+status+": "+error+'\n'+ACTION,StandardOpenOption.CREATE,StandardOpenOption.APPEND);
                err.println("WARNINGS / REQUIRED ACTIONS: "+owned.resolve("WARNINGS.md"));
            }catch(IOException diagnostic){err.println("Could not save marker failure diagnostics: "+diagnostic);}
            return code;
        }
    }
    private static String membership(Path root,Map<?,?> request)throws IOException {
        if(!pin(root.resolve("markers.tsv"),1048576,()->{}).equals(TABLE))throw new IOException("Complete original marker identity differs");
        var panel=ReferenceMarkerPanel.read(new StringReader(utf8(bytes(root.resolve("markers.tsv"),1048576))));
        if(panel.markers().size()!=1246)throw new IOException("All source marker rows required before level selection");
        var input=Files.readAllLines(root.resolve("genes.txt"));var genes=new HashSet<>(input);
        if(genes.size()!=input.size()||genes.stream().anyMatch(x->x.isEmpty()||x.indexOf('\t')>=0||x.indexOf('\0')>=0))throw new IOException("Literal unique IDs, one per line, without header/empty rows required");
        var selected=panel.membership(genes,text(request.get("reference")),text(request.get("annotation_level")));
        StringBuilder result=new StringBuilder(ReferenceMarkerPanel.HEADER).append("\tquery_gene_present\n");
        for(var item:selected) {
            var m=item.marker();result.append(String.join("\t",m.reference(),m.annotationLevel(),m.sourceHeading(),m.sourceLabel(),m.expandedLabel(),m.ontologyLabel(),m.ontologyUrl(),Integer.toString(m.rank()),m.gene(),Boolean.toString(item.present()))).append('\n');
        }
        return result.toString();
    }
    private static Path producer()throws Exception {
        Path path=Path.of(AzimuthMarkersCli.class.getProtectionDomain().getCodeSource().getLocation().toURI()).toRealPath();
        if(!Files.isRegularFile(path))throw new NextflowRuntime.Unavailable("Use and retain the packaged producing JAR");return path;
    }
    private static Map<String,Object> files(Path root)throws IOException {
        var result=new TreeMap<String,Object>();
        for(var entry:tree(root,100,67108864,16777216,()->{}).entrySet()) {
            if(!entry.getValue().kind().equals("file"))throw new IOException("No result links admitted");
            if(!entry.getKey().equals("COMPLETED.json"))result.put(entry.getKey(),entry.getValue().pin());
        }
        return result;
    }
    private static void verify(Path root)throws Exception {
        directory(root);var completed=object(json(root.resolve("COMPLETED.json"),4194304));
        if(!STATUS.equals(completed.get("status"))||!NextflowJson.json(files(root)).equals(NextflowJson.json(completed.get("files"))))throw new IOException("No complete unchanged marker result admitted");
        if(!pin(producer(),1000000000,()->{}).equals(fingerprint(completed.get("producing_jar"),1000000000)))throw new IOException("Identical actual producing JAR required");
        if(!membership(root,object(json(root.resolve("request.json"),1048576))).equals(utf8(bytes(root.resolve("membership.tsv"),16777216))))throw new IOException("Complete exact membership differs");
    }
}
