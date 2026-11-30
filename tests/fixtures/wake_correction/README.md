# Wake carryover regression fixture

Source: user-provided Windows phase-2 diagnostic archive `OpenVSP-main_v20261130.0_diagnostics_phase2_20261130_213035_626337.zip`, `wake_sensitivity/{vlm,asymmetric}/wake_{0,3,10,30}`. Solver SHA256: `f8cc76fc7f14f7ce284bf70ca410039dbe8749b7c155d26c3b75b4c05ebfc98d` (7.2.2, OpenVSP 3.50.5). Synthetic API-generated wings, not an aircraft validation model. Prepared inputs from wake_3; vkey line 2 made relative (all part records retained). Recorded polar/history/group/setup files copied byte-for-byte. Only reference and version lines retained from logs in `solver_identity.txt`; full logs not redistributed. Original hashes of modified or excerpted files below.

```json
{
  "vlm/synthetic.vkey": "341a74758c4a806a8cc61b9a42b03b8d343cce4d4b8bdb4bc2cdb3962d86291b",
  "asymmetric/synthetic.vkey": "9cd19297b8f9f4e03234f3f15c42afc56e8d5ddcdc92313f349e8b2f8f4cdad0",
  "recorded/vlm/wake_0/solver.log": "66db9880d0a13dadad91f96b40d7dd8365b209f549407b0543310e18cbd77b39",
  "recorded/vlm/wake_30/solver.log": "18cc69ab92989982b2636267654997d6364d2d31ba2063cfb44d2c3f7ab42d65",
  "recorded/vlm/wake_3/solver.log": "0f56350d4677434cdda4ac0a91f80a0f2f47019d9b00bb438f02fc847810bf61",
  "recorded/vlm/wake_10/solver.log": "f831bae7d9977f543b06b1b6b14f4796631de1939923f4f7e9d95bb390b66120",
  "recorded/asymmetric/wake_0/solver.log": "b46c1a16ddf3917155bc44f002738499936b107d91e3d9733bb0329763b1ae72",
  "recorded/asymmetric/wake_30/solver.log": "8198bc3be29f88187db92fe27a9362bd9afc94922b23e4be83e4ad2fb9e3f346",
  "recorded/asymmetric/wake_3/solver.log": "14956e328abca4891606d5d6b4a0bcf8735f0d3a63322e79f4a987f0adad3c04",
  "recorded/asymmetric/wake_10/solver.log": "db5e8d3f5a03fe044a9160234f09c4e661b3c699e8e822b49f7cdd9c222cc845"
}
```

Panel prepared inputs: `collect/recovered/panel/scratch/.off_result-n7t5p2vs/case_000001` in the same diagnostic archive. Native POD synthetic model; only the vkey geometry path line was made relative (original SHA256 `9b0de66e9a5a04ba55105ee507962e4944825c2f63db82190283c0afa398b443`).
