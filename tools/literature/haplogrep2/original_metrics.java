import core.SampleFile;
import core.TestSample;
import importer.VcfImporter;
import phylotree.Phylotree;
import phylotree.PhylotreeManager;
import search.ranking.*;
import search.ranking.results.RankedResult;
import util.ExportUtils;
import java.io.File;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;

/** Compare the four original rankers from the method paper. Kimura is library-only. */
public class original_metrics {
    public static void main(String[] args) throws Exception {
        int limit = 25;
        String build = args[1];
        String metric = args[2];
        RankingMethod ranking = switch (metric) {
            case "kulczynski" -> new KulczynskiRanking(limit);
            case "jaccard" -> new JaccardRanking(limit);
            case "hamming" -> new HammingRanking(limit);
            case "kimura2p" -> new Kimura2PRanking(limit);
            default -> throw new IllegalArgumentException(metric);
        };
        var calls = new VcfImporter().load(new File(args[0]), false);
        SampleFile samples = new SampleFile(ExportUtils.vcfTohsd(calls));
        Phylotree tree = PhylotreeManager.getInstance().getPhylotree("phylotree" + build + ".xml",
                                                                    "weights" + build + ".txt");
        samples.updateClassificationResults(tree, ranking);
        try (var out = new PrintWriter(Files.newBufferedWriter(Path.of(args[3])))) {
            out.println("sample\tfirst\tvalue\ttied_candidates\tcensored_at_rank_limit");
            for (TestSample sample : samples.getTestSamples()) {
                RankedResult top = sample.getTopResult();
                List<String> labels = new ArrayList<>();
                for (RankedResult r : sample.getResults()) {
                    if (Double.compare(top.getDistance(), r.getDistance()) != 0) break;
                    labels.add(r.getHaplogroup().toString());
                }
                out.println(String.join("\t", sample.getSampleID(), top.getHaplogroup().toString(),
                    Double.toString(top.getDistance()), String.join("|", labels), Boolean.toString(labels.size() == limit)));
            }
        }
    }
}
