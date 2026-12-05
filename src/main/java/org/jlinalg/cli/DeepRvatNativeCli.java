/* SPDX-License-Identifier: GPL-3.0-or-later */
package org.jlinalg.cli;

import java.io.BufferedWriter;
import java.io.EOFException;
import java.io.IOException;
import java.io.PrintStream;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;
import java.nio.channels.FileChannel;
import java.nio.file.AccessDeniedException;
import java.nio.file.Files;
import java.nio.file.NoSuchFileException;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.Arrays;
import java.util.HashSet;
import java.util.List;
import java.util.Map;
import java.util.Set;
import org.yaml.snakeyaml.LoaderOptions;
import org.yaml.snakeyaml.Yaml;
import org.yaml.snakeyaml.constructor.SafeConstructor;
import org.yaml.snakeyaml.error.YAMLException;

import static org.jlinalg.cli.FollowupSupport.*;

/** Score the original thirty-model ensemble directly from original collator batches on CPU. */
final class DeepRvatNativeCli {
    private static final String HELP = """
            deeprvat score-native --inputs SCORE_RESULTS/native-inputs --models pretrained_models.zip --out NEW_DIR
            [--grouping source|individual] Use deeprvat prepare or deeprvat score --export-native-inputs true to export the original tensors.
            Reads the sample and gene axis TSVs from inside native-inputs. Preserves batch-specific variant padding.
            Produces results/burdens.tsv with one sample/gene per row, 30 score columns and their float32 mean.
            Default source grouping reproduces v1.0.0 substring selection. Individual grouping reports each checkpoint separately.
            """;
    private DeepRvatNativeCli() {}

    static int run(String[] args, PrintStream out, PrintStream err) {
        if (args.length==0 || Arrays.asList(args).contains("--help")) { out.print(HELP); return 0; }
        try {
            // Reserve the destination before checking the remaining required inputs, so skipped runs retain diagnostics.
            var options=options(args,Set.of("inputs","models","out","grouping"));
            int[] code={0};
            transaction(options,"deeprvat-score-native",(dir,manifest) -> {
                Path pending=dir.resolve("scores.partial");
                List<String> warnings=new ArrayList<>();
                try {
                    String grouping=options.getOrDefault("grouping","source");
                    if (!Set.of("source","individual").contains(grouping)) throw new IOException("Choose --grouping source or individual.");
                    boolean sourceGrouping=grouping.equals("source");
                    Path input=Path.of(required(options,"inputs")).toAbsolutePath().normalize();
                    Path archive=Path.of(required(options,"models")).toAbsolutePath().normalize();
                    Path report=input.resolve("manifest.json");
                    String manifestHash=hash(report);
                    var models=DeepRvatNativeModel.load(archive);
                    Map<?,?> data=readManifest(report);
                    Path sampleFile=input.resolve("samples.tsv"), geneFile=input.resolve("genes.tsv");
                    List<String> samples=axis(sampleFile,"sample_id",digest(data,"samples_sha256"));
                    List<String> genes=axis(geneFile,"gene_id",digest(data,"genes_sha256"));
                    if (!(data.get("batches") instanceof List<?> batches) || batches.isEmpty()) throw new IOException("A nonempty ordered batch list is required.");
                    long nonfinite=0;
                    int offset=0;
                    var seenFiles=new HashSet<String>();
                    try (BufferedWriter file=Files.newBufferedWriter(pending)) {
                        String[] header=new String[DeepRvatNativeModel.REPEATS+3];
                        header[0]="sample_id"; header[1]="gene_id";header[header.length-1]="mean";
                        for (int i=0; i<models.length; i++) header[i+2]=(sourceGrouping?"repeat_":"checkpoint_")+i;
                        row(file,header);
                        for (Object value : batches) {
                            if (!(value instanceof Map<?,?> batch)) throw new IOException("Each batch entry must be an indexed object.");
                            if (!(batch.get("file") instanceof String name) || !name.matches("[A-Za-z0-9_.-]+\\.npy") || !seenFiles.add(name))
                                throw new IOException("Supply distinct NPY filenames in the native-inputs directory.");
                            Path source=input.resolve(name);
                            if (!Files.exists(source)) throw new NoSuchFileException(source.toString());
                            var npy=PopsWorkflowNpy.inspect(source,65536,Long.MAX_VALUE,4);
                            int count=integer(batch.get("sample_count"),"sample_count");
                            int start=integer(batch.get("sample_offset"),"sample_offset");
                            if (start!=offset || count<=0 || count>samples.size()-offset || npy.dimensions()!=4
                                    || npy.dimension(0)!=count || npy.dimension(1)!=genes.size() || npy.dimension(2)!=34 || npy.dimension(3)<1)
                                throw new IOException("Batch dimensions or contiguous sample offsets disagree with sample/gene/annotation axes: "+name);
                            if (!(batch.get("shape") instanceof List<?> shape) || shape.size()!=4) throw new IOException("Missing four-dimensional batch shape.");
                            for (int k=0; k<4; k++) if (integer(shape.get(k),"shape")!=npy.dimension(k)) throw new IOException("Manifest and NPY shape differ: "+name);
                            String expected=digest(batch,"sha256");
                            verify(source,expected);
                            nonfinite+=evaluate(npy,models,samples.subList(start,start+count),genes,sourceGrouping,file);
                            verify(source,expected);
                            offset+=count;
                        }
                    }
                    if (offset!=samples.size()) throw new IOException("The manifest is missing final sample rows.");
                    verify(report,manifestHash);
                    verify(archive,DeepRvatNativeModel.ARCHIVE_SHA256);
                    verify(sampleFile,digest(data,"samples_sha256"));
                    verify(geneFile,digest(data,"genes_sha256"));
                    Path results=Files.createDirectory(dir.resolve("results"));
                    Files.move(pending,results.resolve("burdens.tsv"));
                    manifest.put("implementation","native-java-deeprvat-1.0.0-published-ensemble");
                    manifest.put("model_archive_sha256",DeepRvatNativeModel.ARCHIVE_SHA256);
                    manifest.put("grouping",grouping);
                    manifest.put("model_tensors_sha256",DeepRvatNativeModel.WEIGHTS_SHA256);
                    manifest.put("native_inputs_manifest_sha256",manifestHash);
                    manifest.put("sample_axis_sha256",digest(data,"samples_sha256"));manifest.put("gene_axis_sha256",digest(data,"genes_sha256"));
                    manifest.put("batches",batches.size());manifest.put("sample_count",samples.size());manifest.put("gene_count",genes.size());
                    manifest.put("repeat_count",models.length);manifest.put("nonfinite_score_rows",nonfinite);
                    if (sourceGrouping) warnings.add("WARNING. DeepRVAT v1.0.0 source grouping combines 11 checkpoints in repeat_1 and 11 in repeat_2 "
                            + "because the original loader matches directory names by substring. The reported mean weights these repeat channels equally. "
                            + "Use --grouping individual for the unweighted mean of 30 separate checkpoints.");
                    if (nonfinite>0) warnings.add("WARNING. Nonfinite scores occurred in "+nonfinite+" sample/gene rows. Inspect source annotation values and the original collator output before interpretation.");
                    manifest.put("analysis_status",warnings.isEmpty()?"completed":"completed-with-warnings");
                } catch (NoSuchFileException | AccessDeniedException e) {
                    code[0]=3;manifest.put("analysis_status","skipped");
                    warnings.add("SKIP3. Restore the original model ZIP and the complete exported sample, gene and batch files, then retry: "+e.getMessage());
                } catch (IOException | IllegalArgumentException | ArithmeticException e) {
                    code[0]=2;manifest.put("analysis_status","failed");
                    warnings.add("FAIL2. "+e.getMessage()+" Check the public model release and original collator export, then retry in a new directory.");
                } finally {
                    Files.deleteIfExists(pending);
                }
                if (!warnings.isEmpty()) {
                    Files.writeString(dir.resolve("WARNINGS.md"),"# DeepRVAT native scoring\n\n"+String.join("\n\n",warnings)+"\n");
                    warnings.forEach(err::println);
                }
            });
            if (code[0]==0) out.println("Wrote native DeepRVAT scores to "+Path.of(options.get("out"),"results","burdens.tsv"));
            return code[0];
        } catch (Exception e) {
            err.println("FAIL2. "+e.getMessage()+" See deeprvat score-native --help and choose a new output directory.");
            return 2;
        }
    }

    static Map<?,?> readManifest(Path file) throws IOException {
        var opts=new LoaderOptions();
        opts.setAllowDuplicateKeys(false);opts.setMaxAliasesForCollections(0);
        Object parsed;
        try { parsed=new Yaml(new SafeConstructor(opts)).load(Files.readString(file)); }
        catch (YAMLException e) { throw new IOException("Cannot parse the native collator manifest.",e); }
        if (!(parsed instanceof Map<?,?> data) || integer(data.get("schema_version"),"schema_version")!=1)
            throw new IOException("Expected version 1 of the native-inputs manifest.");
        if (!DeepRvatNativeModel.ANNOTATIONS.equals(data.get("annotation_names"))) throw new IOException(
                "All 34 annotation names must match the pinned model in their original order. Re-export using the original model config.");
        return data;
    }

    private static String digest(Map<?,?> data,String key) throws IOException {
        if (!(data.get(key) instanceof String s) || !s.matches("[a-fA-F0-9]{64}")) throw new IOException("Missing SHA-256 field "+key);
        return s;
    }

    private static int integer(Object v,String name) throws IOException {
        if (!(v instanceof Integer i)) throw new IOException("A whole-number "+name+" is required.");
        return i;
    }

    private static void verify(Path path,String expected) throws IOException {
        if (!hash(path).equalsIgnoreCase(expected)) throw new IOException("SHA-256 mismatch for "+path.getFileName()+". Restore its original complete bytes.");
    }

    private static List<String> axis(Path path,String field,String expected) throws IOException {
        verify(path,expected);
        var values=Files.readAllLines(path);
        if (values.size()<2 || !values.get(0).equals(field)) throw new IOException("Expected a nonempty one-column "+field+" TSV.");
        List<String> labels=values.subList(1,values.size());
        var unique=new HashSet<String>();
        for (String label : labels) if (label.isBlank() || label.contains("\t") || !unique.add(label))
            throw new IOException("Empty, duplicate or multi-column "+field+" entry. Restore the original ordered axis.");
        return labels;
    }

    static long evaluate(PopsWorkflowNpy npy,DeepRvatNativeModel[] models,List<String> samples,List<String> genes,boolean sourceGrouping,BufferedWriter out) throws IOException {
        int slots=npy.dimension(3);
        int length=Math.multiplyExact(slots,34);
        int bytes=Math.multiplyExact(length,Float.BYTES);
        if (2L*bytes+4L*slots>Runtime.getRuntime().maxMemory()/2)
            throw new IOException("One sample/gene tensor row exceeds available heap. Increase the Java heap or export smaller source batches.");
        float[] tensor=new float[length];
        var buffer=ByteBuffer.allocate(bytes).order(ByteOrder.LITTLE_ENDIAN);
        int[] active=new int[slots];
        var work=new DeepRvatNativeModel.Workspace();
        double[] scores=new double[models.length];
        String[] fields=new String[models.length+3];
        long nonfinite=0;
        try (FileChannel stream=npy.openContiguousFloat32Payload()) {
            for (String sample : samples) for (String gene : genes) {
                buffer.clear();
                while (buffer.hasRemaining()) if (stream.read(buffer)<0) throw new EOFException("Truncated annotation tensor.");
                buffer.flip();buffer.asFloatBuffer().get(tensor);
                int n=DeepRvatNativeModel.activeSlots(tensor,slots,active);
                fields[0]=sample;fields[1]=gene;
                for (int repeat=0; repeat<models.length; repeat++) {
                    float score=models[repeat].score(tensor,slots,active,n,work);
                    scores[repeat]=score;
                }
                if (sourceGrouping) DeepRvatNativeModel.originalRepeats(scores);
                for (int repeat=0; repeat<scores.length; repeat++) fields[repeat+2]=Float.toString((float)scores[repeat]);
                float mean=DeepRvatNativeModel.mean(scores);
                if (!Float.isFinite(mean)) nonfinite++;
                fields[fields.length-1]=Float.toString(mean);
                row(out,fields);
            }
        }
        return nonfinite;
    }
}
