import dr.inference.trace.LogFileTraces;
import dr.inference.trace.TraceCorrelation;
import dr.inference.trace.TraceList;
import dr.inference.trace.TraceType;
import tracer.traces.CombinedTraces;

import java.io.File;
import java.io.PrintWriter;
import java.nio.file.Files;
import java.nio.file.Path;
import java.util.ArrayList;
import java.util.List;
import java.util.Locale;

/** Export the estimates supplied by a released Tracer binary, without reimplementing them. */
public class original_estimates {
    public static void main(String[] args) throws Exception {
        Locale.setDefault(Locale.ROOT);
        Path out = Files.createDirectory(Path.of(args[0]));
        List<LogFileTraces> inputs = new ArrayList<>();
        for (int i = 2; i < args.length; i++) {
            File file = new File(args[i]);
            LogFileTraces traces = new LogFileTraces(file.getName(), file);
            traces.loadTraces();
            if (!args[1].equals("default")) {
                traces.setBurnIn(Long.parseLong(args[1]));
            }
            inputs.add(traces);
        }
        try (PrintWriter summary = writer(out, "summary.tsv");
             PrintWriter frequencies = writer(out, "frequencies.tsv");
             PrintWriter chains = writer(out, "chains.tsv")) {
            summary.println("chain\tparameter\ttype\tn\tmean\tstderr_mean\tsd\tvariance\tmedian\tmin\tmax\tq025\tq975\thpd_low\thpd_high\tact\tess\tq25\tq75\thpd50_low\thpd50_high\tgeometric_mean\tmode\tmode_count\tmode_probability");
            frequencies.println("chain\tparameter\tvalue\tcount\tprobability\tcredible_set");
            chains.println("chain\tstep\tburnin_states\tburnin_samples\tkept\tmaximum");
            List<TraceList> traces = new ArrayList<>(inputs);
            if (inputs.size() > 1) {
                traces.add(new CombinedTraces("Combined", inputs.toArray(new LogFileTraces[0])));
            }
            for (TraceList chain : traces) {
                row(chains, chain.getName(), chain.getStepSize(), chain.getBurnIn(),
                    chain.getBurninStateCount(), chain.getStateCount(), chain.getMaxState());
                for (int i = 0; i < chain.getTraceCount(); i++) {
                    chain.analyseTrace(i);
                    TraceCorrelation stat = chain.getCorrelationStatistics(i);
                    TraceType type = stat.getTraceType();
                    boolean discrete = type.isDiscrete();
                    String param = chain.getTraceName(i);
                    row(summary, chain.getName(), param, type.name(), chain.getValues(i).size(),
                        stat.getMean(), stat.getStdErrorOfMean(), stat.getStdError(), stat.getVariance(),
                        stat.getMedian(), stat.getMinimum(), stat.getMaximum(), stat.getLowerCPD(),
                        stat.getUpperCPD(), stat.getLowerHPD(), stat.getUpperHPD(), stat.getACT(),
                        stat.getESS(), stat.getQ1(), stat.getQ3(), stat.getHpdLowerCustom(),
                        stat.getHpdUpperCustom(),
                        stat.hasGeometricMean() ? stat.getGeometricMean() : "",
                        discrete ? stat.valueToString(stat.getMode()) : "",
                        discrete ? stat.getFrequencyOfMode() : "",
                        discrete ? stat.getProbabilityOfMode() : "");
                    if (discrete) {
                        for (int category : stat.getValueSet()) {
                            row(frequencies, chain.getName(), param, stat.valueToString(category),
                                stat.getFrequencyCounter().getFrequency(category),
                                stat.getFrequencyCounter().getProbability(category),
                                stat.getCredibleSet().contains(category));
                        }
                    }
                }
            }
        }
    }

    private static PrintWriter writer(Path out, String name) throws Exception {
        return new PrintWriter(Files.newBufferedWriter(out.resolve(name)));
    }

    private static void row(PrintWriter stream, Object... fields) {
        for (int i = 0; i < fields.length; i++) {
            if (i > 0) stream.print('\t');
            stream.print(fields[i]);
        }
        stream.println();
    }
}
