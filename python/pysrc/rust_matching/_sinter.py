"""sinter decoders backed by rust_matching."""

import numpy as np
import sinter

from rust_matching._core import Matching


class _Compiled(sinter.CompiledDecoder):
    def __init__(self, matching, correlated, reweighting_strength):
        self.matching = matching
        self.correlated = correlated
        self.reweighting_strength = reweighting_strength

    def decode_shots_bit_packed(self, *, bit_packed_detection_event_data: np.ndarray) -> np.ndarray:
        return self.matching.decode_batch(
            bit_packed_detection_event_data,
            bit_packed_shots=True,
            bit_packed_predictions=True,
            enable_correlations=self.correlated,
            reweighting_strength=self.reweighting_strength,
        )


class RustMatchingDecoder(sinter.Decoder):
    """Minimum-weight perfect matching with rust_matching, for sinter."""

    def __init__(self, correlated=False, reweighting_strength=1.0):
        self.correlated = correlated
        self.reweighting_strength = reweighting_strength

    def compile_decoder_for_dem(self, *, dem) -> sinter.CompiledDecoder:
        m = Matching.from_detector_error_model(dem, enable_correlations=self.correlated)
        return _Compiled(m, self.correlated, self.reweighting_strength)

    def decode_via_files(self, *, num_shots, num_dets, num_obs, dem_path, dets_b8_in_path,
                         obs_predictions_b8_out_path, tmp_dir):
        m = Matching.from_detector_error_model_file(dem_path, enable_correlations=self.correlated)
        width = (num_dets + 7) // 8
        shots = np.fromfile(dets_b8_in_path, dtype=np.uint8).reshape(num_shots, width)
        predictions = m.decode_batch(shots, bit_packed_shots=True, bit_packed_predictions=True,
                                     enable_correlations=self.correlated,
                                     reweighting_strength=self.reweighting_strength)
        predictions.tofile(obs_predictions_b8_out_path)
