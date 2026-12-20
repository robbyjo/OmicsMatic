/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import javax.imageio.ImageIO;
import static org.jlinalg.cli.FollowupSupport.*;

final class LoupeToolsCli {
    private LoupeToolsCli() {}
    static int run(String[] args,PrintStream out,PrintStream err) {
        if(args.length==0 || Arrays.asList(args).contains("--help")) {
            out.println("""
                    loupe-tools --method edit --positions tissue_positions.csv --image IMAGE.png
                       --scalefactors scalefactors_json.json --resolution hires|lowres|full --out NEW_DIR
                    loupe-tools --method apply --positions tissue_positions.csv [--edits selection.json] --out NEW_DIR
                    Both methods accept --alignment ORIGINAL.json and --landmarks MATCHES.tsv.
                    Open results/editor.html locally to select tissue and biopsies. See docs/loupe-tools.md.
                    """ + LoupeExport.HELP); return 0;
        }
        try {
            if (args[0].equals("prepare") || args[0].equals("export"))
                return LoupeExport.run(args,out,err);
            var opt=options(args,Set.of("method","positions","alignment","edits","landmarks","image","scalefactors","resolution","out"));
            String method=required(opt,"method");
            boolean editing=method.equals("edit");
            if(!editing && !method.equals("apply")) throw new IOException("Choose edit or apply");
            if(!editing && List.of("image","resolution","scalefactors").stream().anyMatch(opt::containsKey))
                throw new IOException("Image display options apply only to edit");
            int[] status={0};
            transaction(opt,"loupe-tools",(dir,manifest)->{
                Path pending=Files.createDirectory(dir.resolve("pending"));
                try {
                    var paths=new LinkedHashMap<String,Path>();
                    var hashes=new LinkedHashMap<Path,String>();
                    for(String k:List.of("positions","alignment","edits","landmarks","image","scalefactors")) if(opt.containsKey(k)) {
                        Path file=Path.of(required(opt,k)).toRealPath();
                        paths.put(k,file);hashes.put(file,hash(file));
                    }
                    if(!paths.containsKey("positions")) throw new IOException("Supply the classic Visium position table with its spot barcodes");
                    String identity=hashes.get(paths.get("positions"))+"\n"+hashes.get(paths.get("alignment"))+"\n"+hashes.get(paths.get("landmarks"));
                    LoupeAlignment layout=paths.containsKey("alignment")?new LoupeAlignment(paths.get("alignment")):null;
                    double scale=1,diameter=0;
                    if(editing) {
                        if(!paths.containsKey("image") || !paths.containsKey("scalefactors")) throw new IOException("Supply the matching image and its Space Ranger scalefactors");
                        var factors=LoupeAlignment.object(LoupeAlignment.json(paths.get("scalefactors")));
                        scale=switch(required(opt,"resolution")) {
                            case "hires" -> LoupeAlignment.number(factors.get("tissue_hires_scalef"),"hires scale");
                            case "lowres" -> LoupeAlignment.number(factors.get("tissue_lowres_scalef"),"lowres scale");
                            case "full" -> 1;
                            default -> throw new IOException("Choose hires, lowres or full");
                        };
                        diameter=LoupeAlignment.number(factors.get("spot_diameter_fullres"),"spot diameter");
                        if(scale<=0 || diameter<=0) throw new IOException("Image scale and spot diameter must be positive");
                    }
                    var selection=new LoupeSelection(paths.get("positions"),layout,paths.get("landmarks"),diameter,identity);
                    int actions=paths.containsKey("edits")?selection.apply(paths.get("edits")):0;
                    int selected=selection.write(pending);
                    if(editing) editor(selection,paths.get("image"),scale,paths.get("edits"),pending);
                    var warnings=new ArrayList<String>();
                    if(selection.flagDifferences>0) warnings.add(selection.flagDifferences+" input tissue flags differed. The Loupe alignment supplied the starting tissue mask.");
                    if(selected==0) warnings.add("No spots selected. Check the image, slide and selection before downstream analysis.");
                    if(selection.fit!=null) {
                        var f=selection.fit;
                        manifest.put("landmark_fit",Map.of("points",f.landmarks(),"rms_pixels",f.rms(),"maximum_pixels",f.max()));
                        warnings.add("Review the fitted overlay on the original image. Maximum landmark residual in full-resolution pixels: "+f.max()+".");
                    }
                    RegenieRuntime.verify(hashes);
                    var pins=new LinkedHashMap<String,String>(); paths.forEach((k,p)->pins.put(k,hashes.get(p)));
                    manifest.put("input_sha256",pins);manifest.put("selection_source",selection.source);
                    manifest.put("total_spots",selection.spots.size());manifest.put("selected_spots",selected);manifest.put("edit_actions",actions);
                    if(!warnings.isEmpty()) {Files.write(dir.resolve("WARNINGS.md"),warnings);err.println("LOUPE WARNING. "+String.join(" ",warnings));}
                    Files.move(pending,dir.resolve("results"));
                    manifest.put("analysis_status",warnings.isEmpty()?"completed":"completed-with-warnings");
                } catch(Exception ex) {
                    status[0]=2;manifest.put("analysis_status","failed");
                    String message="LOUPE FAILED. "+ex.getMessage()+" Check the slide, image scale, inputs and edit source, then retry in a new directory.";
                    Files.writeString(dir.resolve("WARNINGS.md"),message+"\n");err.println(message);
                } finally {
                    if(Files.exists(pending)) try(var files=Files.walk(pending)) {
                        for(var p:files.sorted(Comparator.reverseOrder()).toList()) Files.delete(p);
                    }
                }
            });
            return status[0];
        } catch(Exception ex) {err.println("LOUPE FAILED. "+ex.getMessage());return 2;}
    }
    private static void editor(LoupeSelection s,Path image,double scale,Path edits,Path dir) throws IOException {
        var data=new LinkedHashMap<String,Object>();data.put("source",s.source);data.put("format",LoupeSelection.FORMAT);data.put("scale",scale);
        data.put("slide",s.layout==null?"Visium positions":s.layout.root.get("serialNumber")+" · "+s.layout.root.get("area"));
        var points=new ArrayList<Object>(); for(var p:s.spots) points.add(List.of(p.barcode(),p.x(),p.y(),p.diameter(),p.initial()));
        data.put("spots",points); var fid=new ArrayList<Object>();
        if(s.layout!=null) for(var m:s.layout.fiducials.values())
            fid.add(List.of(m.grid().row(),m.grid().col(),m.get("imageX"),m.get("imageY")));
        data.put("fiducials",fid);data.put("actions",edits==null?List.of():LoupeAlignment.object(LoupeAlignment.json(edits)).get("actions"));
        String mime;
        try (var input=ImageIO.createImageInputStream(image.toFile())) {
            if(input==null) throw new IOException("Image is unreadable");
            var readers=ImageIO.getImageReaders(input); if(!readers.hasNext()) throw new IOException("Expected a PNG or JPEG preview");
            var reader=readers.next();
            try {
                reader.setInput(input,true,true);mime=switch(reader.getFormatName().toLowerCase(Locale.ROOT)) {
                    case "jpeg","jpg" -> "image/jpeg"; case "png" -> "image/png";
                    default -> throw new IOException("Use a PNG or JPEG preview of the registered image");
                };
                data.put("width",reader.getWidth(0));data.put("height",reader.getHeight(0));
            } finally {reader.dispose();}
        }
        String template;
        try(var stream=LoupeToolsCli.class.getResourceAsStream("loupe-editor.html")) {
            if(stream==null) throw new IOException("Packaged Loupe editor is unavailable");
            template=new String(stream.readAllBytes(),StandardCharsets.UTF_8);
        }
        Files.writeString(dir.resolve("editor.html"),template.replace("@@MIME@@",mime)
                .replace("@@DATA@@",NextflowJson.parameters(data).replace("<","\\u003c")));
        // Keep image bytes separate so a large microscope preview need not be embedded or re-encoded.
        Files.copy(image,dir.resolve(mime.equals("image/png")?"preview.png":"preview.jpg"));
    }
}
