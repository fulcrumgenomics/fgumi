//! The step graph of every sort chain shape, captured on the commit that adds
//! these snapshots ("test(sort): pin the step graph of every sort chain
//! shape": the production code before the sort-sink refactor plus its
//! `cfg(test)` settings records) by `sort_chain_graph_is_unchanged` through
//! its `sort_graph` rendering: the pool size, the scheduler, the refill
//! hints, the detached steps with their driver labels, the settings the sort
//! and output-writer steps were built with, then `dag_at`.
//!
//! These are the refactor's equivalence oracle. A change to any constant is a
//! change to a sort chain's graph (its steps, their order, kinds, caps,
//! placement, queues, wake plan, scheduling or step settings) and needs its
//! own justification; it is never a by-product of moving code. Group-containing
//! snapshots include the subsequently added default half-mapped join.

pub(super) const STANDALONE_BAM_COORDINATE: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindCoordinateBoundaries on sort-coord
detached: SortCoordinateRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (19 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindCoordinateBoundaries
      wake: .0 → FindCoordinateBoundaries Driver(0)
  [3] FindCoordinateBoundaries Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractCoordinateKeys
      wake: .0 → ExtractCoordinateKeys Pool
  [4] ExtractCoordinateKeys    Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortCoordinateRun
      wake: .0 → SortCoordinateRun Driver(0)
  [5] SortCoordinateRun        Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [18] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_BAM_QUERYNAME: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindQuerynameBoundaries on sort-coord
detached: SortQuerynameRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=false
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=false
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=false
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (19 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindQuerynameBoundaries
      wake: .0 → FindQuerynameBoundaries Driver(0)
  [3] FindQuerynameBoundaries  Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractQuerynameKeys
      wake: .0 → ExtractQuerynameKeys Pool
  [4] ExtractQuerynameKeys     Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortQuerynameRun
      wake: .0 → SortQuerynameRun Driver(0)
  [5] SortQuerynameRun         Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [18] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_BAM_QUERYNAME_NATURAL: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindQuerynameBoundaries on sort-coord
detached: SortQuerynameRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=false
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=false
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=false
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (19 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindQuerynameBoundaries
      wake: .0 → FindQuerynameBoundaries Driver(0)
  [3] FindQuerynameBoundaries  Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractQuerynameKeys
      wake: .0 → ExtractQuerynameKeys Pool
  [4] ExtractQuerynameKeys     Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortQuerynameRun
      wake: .0 → SortQuerynameRun Driver(0)
  [5] SortQuerynameRun         Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [18] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_BAM_TEMPLATE_COORDINATE: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindTemplateBoundaries on sort-coord
detached: SortTemplateRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (19 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindTemplateBoundaries
      wake: .0 → FindTemplateBoundaries Driver(0)
  [3] FindTemplateBoundaries   Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractTemplateKeys
      wake: .0 → ExtractTemplateKeys Pool
  [4] ExtractTemplateKeys      Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortTemplateRun
      wake: .0 → SortTemplateRun Driver(0)
  [5] SortTemplateRun          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [18] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_SAM_COORDINATE: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [9] SortSpillDecompress branch 0 requires_drain_first=false
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: SortBuffer: memory_limit=268435456 sort_threads=4
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (17 steps):
  [0] ReadSamChunks            Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ParseSamChunk
      wake: .0 → ParseSamChunk Pool
  [1] ParseSamChunk            Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → DecodedRecordBatchToRecordBatch
      wake: .0 → DecodedRecordBatchToRecordBatch Pool
  [2] DecodedRecordBatchToRecordBatch Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortBuffer
      wake: .0 → SortBuffer Worker(1)
  [3] SortBuffer               Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather Driver(0)
  [4] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [5] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [6] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [7] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [8] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [9] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [10] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [11] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [12] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [13] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [14] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [15] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [16] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_SAM_QUERYNAME: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [9] SortSpillDecompress branch 0 requires_drain_first=false
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=false
settings: SortBuffer: memory_limit=268435456 sort_threads=4
settings: SpillBlockCompress: codec=Zstd level=1 index=false
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=false
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (17 steps):
  [0] ReadSamChunks            Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ParseSamChunk
      wake: .0 → ParseSamChunk Pool
  [1] ParseSamChunk            Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → DecodedRecordBatchToRecordBatch
      wake: .0 → DecodedRecordBatchToRecordBatch Pool
  [2] DecodedRecordBatchToRecordBatch Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortBuffer
      wake: .0 → SortBuffer Worker(1)
  [3] SortBuffer               Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather Driver(0)
  [4] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [5] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [6] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [7] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [8] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [9] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [10] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [11] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [12] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [13] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [14] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [15] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [16] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_SAM_QUERYNAME_NATURAL: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [9] SortSpillDecompress branch 0 requires_drain_first=false
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=false
settings: SortBuffer: memory_limit=268435456 sort_threads=4
settings: SpillBlockCompress: codec=Zstd level=1 index=false
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=false
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (17 steps):
  [0] ReadSamChunks            Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ParseSamChunk
      wake: .0 → ParseSamChunk Pool
  [1] ParseSamChunk            Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → DecodedRecordBatchToRecordBatch
      wake: .0 → DecodedRecordBatchToRecordBatch Pool
  [2] DecodedRecordBatchToRecordBatch Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortBuffer
      wake: .0 → SortBuffer Worker(1)
  [3] SortBuffer               Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather Driver(0)
  [4] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [5] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [6] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [7] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [8] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [9] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [10] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [11] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [12] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [13] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [14] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [15] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [16] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_SAM_TEMPLATE_COORDINATE: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [9] SortSpillDecompress branch 0 requires_drain_first=false
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: SortBuffer: memory_limit=268435456 sort_threads=4
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (17 steps):
  [0] ReadSamChunks            Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ParseSamChunk
      wake: .0 → ParseSamChunk Pool
  [1] ParseSamChunk            Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → DecodedRecordBatchToRecordBatch
      wake: .0 → DecodedRecordBatchToRecordBatch Pool
  [2] DecodedRecordBatchToRecordBatch Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortBuffer
      wake: .0 → SortBuffer Worker(1)
  [3] SortBuffer               Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather Driver(0)
  [4] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [5] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [6] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [7] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [8] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [9] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [10] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [11] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [12] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [13] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [14] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [15] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [16] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_RECORD_STREAM: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [7] SortSpillDecompress branch 0 requires_drain_first=false
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: SortBuffer: memory_limit=268435456 sort_threads=4
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (15 steps):
  [0] RecordStreamSource       Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortBuffer
      wake: .0 → SortBuffer Worker(1)
  [1] SortBuffer               Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather Driver(0)
  [2] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [3] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [4] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [5] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [6] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [7] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [8] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [9] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [10] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [11] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [12] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [13] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [14] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_INDEX: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindCoordinateBoundaries on sort-coord
detached: SortCoordinateRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: true })
settings: BgzfCompress<OutputBlock>: level=5 index=true capped=false
settings: WriteBgzfFile: level=5 bai=true detached=true
Pipeline DAG (19 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindCoordinateBoundaries
      wake: .0 → FindCoordinateBoundaries Driver(0)
  [3] FindCoordinateBoundaries Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractCoordinateKeys
      wake: .0 → ExtractCoordinateKeys Pool
  [4] ExtractCoordinateKeys    Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortCoordinateRun
      wake: .0 → SortCoordinateRun Driver(0)
  [5] SortCoordinateRun        Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [18] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_CAPS: &str = r"threads: 8
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindTemplateBoundaries on sort-coord
detached: SortTemplateRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=134217728 merge=134217728 phase2=4 range=true
settings: ReadBlocks: total=134217728
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=true
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (19 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1 cap=sort-phase1(2)
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindTemplateBoundaries
      wake: .0 → FindTemplateBoundaries Driver(0)
  [3] FindTemplateBoundaries   Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractTemplateKeys
      wake: .0 → ExtractTemplateKeys Pool
  [4] ExtractTemplateKeys      Parallel sticky=false branches=1 cap=sort-phase1(2) placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortTemplateRun
      wake: .0 → SortTemplateRun Driver(0)
  [5] SortTemplateRun          Detached sticky=false branches=1 cap=sort-phase1(2)
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1 cap=sort-phase1(2)
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1 cap=phased(sort-phase1(2)→sort-phase2(4))
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 cap=phased(sort-phase1(2)→sort-phase2(4)) (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1 cap=phased(sort-phase1(2)→sort-phase2(4))
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 cap=sort-phase2(4) (sink)
      wake: (sink) Pool
  [17] BgzfCompress             Parallel sticky=false branches=1 cap=sort-phase2(4)
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [18] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_READ_STREAMS_AUTO: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [13] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindTemplateBoundaries on sort-coord
detached: SortTemplateRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (21 steps):
  [0] PlanInputReads           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadInputSlices
      wake: .0 → PreadInputSlices Pool
  [1] PreadInputSlices         Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FrameBgzfBlocks
      wake: .0 → FrameBgzfBlocks Worker(0)
  [2] FrameBgzfBlocks          Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [3] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [4] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindTemplateBoundaries
      wake: .0 → FindTemplateBoundaries Driver(0)
  [5] FindTemplateBoundaries   Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractTemplateKeys
      wake: .0 → ExtractTemplateKeys Pool
  [6] ExtractTemplateKeys      Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortTemplateRun
      wake: .0 → SortTemplateRun Driver(0)
  [7] SortTemplateRun          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [8] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [9] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [10] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [11] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [12] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [13] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [14] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [15] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [16] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [17] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [18] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [19] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [20] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_QUERYNAME_CAPS: &str = r"threads: 8
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindQuerynameBoundaries on sort-coord
detached: SortQuerynameRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=201326592 merge=201326592 phase2=2 range=false
settings: ReadBlocks: total=201326592
settings: SpillBlockCompress: codec=Zstd level=1 index=false
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=false
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=true
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (19 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1 cap=sort-phase1(3)
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindQuerynameBoundaries
      wake: .0 → FindQuerynameBoundaries Driver(0)
  [3] FindQuerynameBoundaries  Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractQuerynameKeys
      wake: .0 → ExtractQuerynameKeys Pool
  [4] ExtractQuerynameKeys     Parallel sticky=false branches=1 cap=sort-phase1(3) placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortQuerynameRun
      wake: .0 → SortQuerynameRun Driver(0)
  [5] SortQuerynameRun         Detached sticky=false branches=1 cap=sort-phase1(3)
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1 cap=sort-phase1(3)
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1 cap=phased(sort-phase1(3)→sort-phase2(2))
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 cap=phased(sort-phase1(3)→sort-phase2(2)) (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1 cap=phased(sort-phase1(3)→sort-phase2(2))
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 3200 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 cap=sort-phase2(2) (sink)
      wake: (sink) Pool
  [17] BgzfCompress             Parallel sticky=false branches=1 cap=sort-phase2(2)
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [18] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_ONE_THREAD: &str = r"threads: 1
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindTemplateBoundaries on sort-coord
detached: SortTemplateRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=67108864 merge=67108864 phase2=1 range=true
settings: ReadBlocks: total=67108864
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (19 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Worker(0)
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindTemplateBoundaries
      wake: .0 → FindTemplateBoundaries Driver(0)
  [3] FindTemplateBoundaries   Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractTemplateKeys
      wake: .0 → ExtractTemplateKeys None
  [4] ExtractTemplateKeys      Parallel sticky=false branches=1 placement=ExcludeReader host=driver(sort-coord)
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortTemplateRun
      wake: .0 → SortTemplateRun None
  [5] SortTemplateRun          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Worker(0)
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Worker(0)
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices None, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress None
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink)
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Worker(0)
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 1600 } None → MergeWork
      wake: .0 → BgzfCompress Worker(0), .1 → MergeWork Worker(0)
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink)
  [17] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [18] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_TWO_THREADS: &str = r"threads: 2
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindTemplateBoundaries on sort-coord
detached: SortTemplateRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=134217728 merge=134217728 phase2=2 range=true
settings: ReadBlocks: total=134217728
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (19 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindTemplateBoundaries
      wake: .0 → FindTemplateBoundaries Driver(0)
  [3] FindTemplateBoundaries   Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractTemplateKeys
      wake: .0 → ExtractTemplateKeys Pool
  [4] ExtractTemplateKeys      Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortTemplateRun
      wake: .0 → SortTemplateRun Driver(0)
  [5] SortTemplateRun          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 3200 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [18] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const STANDALONE_BGZF_SPILL: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindTemplateBoundaries on sort-coord
detached: SortTemplateRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: WriteBgzfFile on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=false
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Bgzf level=1 index=false
settings: SpillWrite: codec=Bgzf max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Bgzf level=1 index=false
settings: WriteConsolidatedRun: codec=Bgzf
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=true
Pipeline DAG (19 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindTemplateBoundaries
      wake: .0 → FindTemplateBoundaries Driver(0)
  [3] FindTemplateBoundaries   Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractTemplateKeys
      wake: .0 → ExtractTemplateKeys Pool
  [4] ExtractTemplateKeys      Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortTemplateRun
      wake: .0 → SortTemplateRun Driver(0)
  [5] SortTemplateRun          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Driver(1)
  [18] WriteBgzfFile            Detached sticky=true branches=0 (sink)
      wake: (sink)
";

#[cfg(feature = "cram")]
pub(super) const STANDALONE_CRAM: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindCoordinateBoundaries on sort-coord
detached: SortCoordinateRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: CramWrite on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=None
settings: CramPack: level=5 may_be_mapped=true crai=false detached=true
Pipeline DAG (20 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindCoordinateBoundaries
      wake: .0 → FindCoordinateBoundaries Driver(0)
  [3] FindCoordinateBoundaries Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractCoordinateKeys
      wake: .0 → ExtractCoordinateKeys Pool
  [4] ExtractCoordinateKeys    Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortCoordinateRun
      wake: .0 → SortCoordinateRun Driver(0)
  [5] SortCoordinateRun        Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → CramPack
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → CramPack Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] CramPack                 Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → CramEncode
      wake: .0 → CramEncode Pool
  [18] CramEncode               Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → CramWrite
      wake: .0 → CramWrite Driver(1)
  [19] CramWrite                Detached sticky=true branches=0 (sink)
      wake: (sink)
";

#[cfg(feature = "cram")]
pub(super) const STANDALONE_CRAM_INDEX: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindCoordinateBoundaries on sort-coord
detached: SortCoordinateRun on sort-coord
detached: SpillGather on sort-coord
detached: SpillWrite on sort-io
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: CramWrite on sort-io
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=true
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=None
settings: CramPack: level=5 may_be_mapped=true crai=true detached=true
Pipeline DAG (20 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindCoordinateBoundaries
      wake: .0 → FindCoordinateBoundaries Driver(0)
  [3] FindCoordinateBoundaries Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractCoordinateKeys
      wake: .0 → ExtractCoordinateKeys Pool
  [4] ExtractCoordinateKeys    Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortCoordinateRun
      wake: .0 → SortCoordinateRun Driver(0)
  [5] SortCoordinateRun        Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Driver(1)
  [8] SpillWrite               Detached sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → CramPack
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → CramPack Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] CramPack                 Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → CramEncode
      wake: .0 → CramEncode Pool
  [18] CramEncode               Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → CramWrite
      wake: .0 → CramWrite Driver(1)
  [19] CramWrite                Detached sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const SORT_GROUP: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindTemplateBoundaries on sort-coord
detached: SortTemplateRun on sort-coord
detached: SpillGather on sort-coord
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=false
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: BgzfCompress: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=false
Pipeline DAG (26 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindTemplateBoundaries
      wake: .0 → FindTemplateBoundaries Driver(0)
  [3] FindTemplateBoundaries   Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractTemplateKeys
      wake: .0 → ExtractTemplateKeys Pool
  [4] ExtractTemplateKeys      Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortTemplateRun
      wake: .0 → SortTemplateRun Driver(0)
  [5] SortTemplateRun          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Worker(3)
  [8] SpillWrite               Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → DecodeFromRecords
      .1: FixedByteBounded { limit_bytes: 6912 } None → MergeWork
      wake: .0 → DecodeFromRecords Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] DecodeFromRecords        Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → GroupByPosition
      wake: .0 → GroupByPosition Pool
  [18] GroupByPosition          Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → GroupAssign
      wake: .0 → GroupAssign Pool
  [19] GroupAssign              Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → JoinHalfMapped
      wake: .0 → JoinHalfMapped Pool
  [20] JoinHalfMapped           Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → GroupFinish
      wake: .0 → GroupFinish Pool
  [21] GroupFinish              Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → MiAssignGroups
      wake: .0 → MiAssignGroups Pool
  [22] MiAssignGroups           Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SerializeGroups
      wake: .0 → SerializeGroups Pool
  [23] SerializeGroups          Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → BgzfCompress
      wake: .0 → BgzfCompress Pool
  [24] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Worker(3)
  [25] WriteBgzfFile            Serial sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const SORT_DEDUP: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindTemplateBoundaries on sort-coord
detached: SortTemplateRun on sort-coord
detached: SpillGather on sort-coord
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=false
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: BgzfCompress: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=false
Pipeline DAG (26 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindTemplateBoundaries
      wake: .0 → FindTemplateBoundaries Driver(0)
  [3] FindTemplateBoundaries   Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractTemplateKeys
      wake: .0 → ExtractTemplateKeys Pool
  [4] ExtractTemplateKeys      Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortTemplateRun
      wake: .0 → SortTemplateRun Driver(0)
  [5] SortTemplateRun          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Worker(3)
  [8] SpillWrite               Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → DecodeFromRecords
      .1: FixedByteBounded { limit_bytes: 6912 } None → MergeWork
      wake: .0 → DecodeFromRecords Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] DecodeFromRecords        Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → GroupByPosition
      wake: .0 → GroupByPosition Pool
  [18] GroupByPosition          Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → DedupProcess
      wake: .0 → DedupProcess Pool
  [19] DedupProcess             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → DedupJoin
      wake: .0 → DedupJoin Pool
  [20] DedupJoin                Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → MiAssignDedup
      wake: .0 → MiAssignDedup Pool
  [21] MiAssignDedup            Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → DedupSerialize
      wake: .0 → DedupSerialize Pool
  [22] DedupSerialize           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → DedupOrder
      wake: .0 → DedupOrder Pool
  [23] DedupOrder               Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      wake: .0 → BgzfCompress Pool
  [24] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Worker(3)
  [25] WriteBgzfFile            Serial sticky=true branches=0 (sink)
      wake: (sink)
";

#[cfg(feature = "consensus")]
pub(super) const SORT_GROUP_SIMPLEX: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindTemplateBoundaries on sort-coord
detached: SortTemplateRun on sort-coord
detached: SpillGather on sort-coord
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=false
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: BgzfCompress: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=false
Pipeline DAG (27 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindTemplateBoundaries
      wake: .0 → FindTemplateBoundaries Driver(0)
  [3] FindTemplateBoundaries   Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractTemplateKeys
      wake: .0 → ExtractTemplateKeys Pool
  [4] ExtractTemplateKeys      Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortTemplateRun
      wake: .0 → SortTemplateRun Driver(0)
  [5] SortTemplateRun          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Worker(3)
  [8] SpillWrite               Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → DecodeFromRecords
      .1: FixedByteBounded { limit_bytes: 6912 } None → MergeWork
      wake: .0 → DecodeFromRecords Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] DecodeFromRecords        Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → GroupByPosition
      wake: .0 → GroupByPosition Pool
  [18] GroupByPosition          Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → GroupAssign
      wake: .0 → GroupAssign Pool
  [19] GroupAssign              Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → JoinHalfMapped
      wake: .0 → JoinHalfMapped Pool
  [20] JoinHalfMapped           Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → GroupFinish
      wake: .0 → GroupFinish Pool
  [21] GroupFinish              Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → MiAssignGroups
      wake: .0 → MiAssignGroups Pool
  [22] MiAssignGroups           Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → TemplatesToMiGroups
      wake: .0 → TemplatesToMiGroups Pool
  [23] TemplatesToMiGroups      Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SimplexConsensus
      wake: .0 → SimplexConsensus Pool
  [24] SimplexConsensus         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → BgzfCompress
      wake: .0 → BgzfCompress Pool
  [25] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Worker(3)
  [26] WriteBgzfFile            Serial sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const TEMPLATES_SORT_TERMINAL: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [13] SortSpillDecompress branch 0 requires_drain_first=false
detached: SpillGather on sort-coord
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=2 range=true
settings: SortBuffer: memory_limit=268435456 sort_threads=4
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=false
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=false
Pipeline DAG (21 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfDecompress
      wake: .0 → BgzfDecompress Pool
  [1] BgzfDecompress           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindBamBoundaries
      wake: .0 → FindBamBoundaries Pool
  [2] FindBamBoundaries        Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → DecodeRecords
      wake: .0 → DecodeRecords Pool
  [3] DecodeRecords            Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → AssembleTemplates
      wake: .0 → AssembleTemplates Pool
  [4] AssembleTemplates        Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → correct
      wake: .0 → correct Pool
  [5] correct                  Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → TemplatesToRecordBatch
      wake: .0 → TemplatesToRecordBatch Pool
  [6] TemplatesToRecordBatch   Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortBuffer
      wake: .0 → SortBuffer Worker(1)
  [7] SortBuffer               Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather Driver(0)
  [8] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [9] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Worker(3)
  [10] SpillWrite               Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [11] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [12] PreadSpillSlices         Parallel sticky=false branches=1 cap=phased(uncapped→sort-phase2(2))
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [13] SortSpillDecompress      Parallel sticky=false branches=0 cap=phased(uncapped→sort-phase2(2)) (sink)
      wake: (sink) Pool
  [14] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [15] SpillBlockCompressConsolidation Parallel sticky=false branches=1 cap=phased(uncapped→sort-phase2(2))
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [16] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [17] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 3200 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [18] MergeWork                Parallel sticky=false branches=0 cap=sort-phase2(2) (sink)
      wake: (sink) Pool
  [19] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Worker(3)
  [20] WriteBgzfFile            Serial sticky=true branches=0 (sink)
      wake: (sink)
";

pub(super) const TEMPLATES_SORT_GROUP_PENDING_HEADER: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [13] SortSpillDecompress branch 0 requires_drain_first=false
detached: SpillGather on sort-coord
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: SortBuffer: memory_limit=268435456 sort_threads=4
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=false
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: BgzfCompress: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=false
Pipeline DAG (28 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfDecompress
      wake: .0 → BgzfDecompress Pool
  [1] BgzfDecompress           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindBamBoundaries
      wake: .0 → FindBamBoundaries Pool
  [2] FindBamBoundaries        Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → DecodeRecords
      wake: .0 → DecodeRecords Pool
  [3] DecodeRecords            Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → AssembleTemplates
      wake: .0 → AssembleTemplates Pool
  [4] AssembleTemplates        Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → correct
      wake: .0 → correct Pool
  [5] correct                  Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → TemplatesToRecordBatch
      wake: .0 → TemplatesToRecordBatch Pool
  [6] TemplatesToRecordBatch   Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortBuffer
      wake: .0 → SortBuffer Worker(1)
  [7] SortBuffer               Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather Driver(0)
  [8] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [9] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Worker(3)
  [10] SpillWrite               Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [11] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [12] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [13] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [14] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [15] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [16] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [17] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → DecodeFromRecords
      .1: FixedByteBounded { limit_bytes: 6912 } None → MergeWork
      wake: .0 → DecodeFromRecords Pool, .1 → MergeWork Pool
  [18] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [19] DecodeFromRecords        Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → GroupByPosition
      wake: .0 → GroupByPosition Pool
  [20] GroupByPosition          Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → GroupAssign
      wake: .0 → GroupAssign Pool
  [21] GroupAssign              Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → JoinHalfMapped
      wake: .0 → JoinHalfMapped Pool
  [22] JoinHalfMapped           Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → GroupFinish
      wake: .0 → GroupFinish Pool
  [23] GroupFinish              Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → MiAssignGroups
      wake: .0 → MiAssignGroups Pool
  [24] MiAssignGroups           Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SerializeGroups
      wake: .0 → SerializeGroups Pool
  [25] SerializeGroups          Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → BgzfCompress
      wake: .0 → BgzfCompress Pool
  [26] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Worker(3)
  [27] WriteBgzfFile            Serial sticky=true branches=0 (sink)
      wake: (sink)
";

#[cfg(feature = "consensus")]
pub(super) const TWO_SORTS_TRAILING: &str = r"threads: 4
scheduler: refill-drain
refill: sort through [11] SortSpillDecompress branch 0 requires_drain_first=false
refill: realign-sort through [33] SortSpillDecompress branch 0 requires_drain_first=false
detached: ReadBlocks on sort-coord
detached: FindTemplateBoundaries on sort-coord
detached: SortTemplateRun on sort-coord
detached: SpillGather on sort-coord
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
detached: SpillGather on sort-coord
detached: ConsolidateRuns on sort-io
detached: WriteConsolidatedRun on sort-io
detached: SortMerge on sort-coord
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: ReadBlocks: total=268435456
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=false
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SpillReadPlanner: total=268435456 merge=268435456 phase2=4 range=true
settings: SortBuffer: memory_limit=268435456 sort_threads=4
settings: SpillBlockCompress: codec=Zstd level=1 index=true
settings: SpillWrite: codec=Zstd max_temp_files=nofile detached=false
settings: SpillBlockCompressConsolidation: codec=Zstd level=1 index=true
settings: WriteConsolidatedRun: codec=Zstd
settings: SortMerge<CompressibleBlockOutput>: output_compression=Some(OutputCompression { level: 5, index_bam: false })
settings: BgzfCompress<OutputBlock>: level=5 index=false capped=false
settings: WriteBgzfFile: level=5 bai=false detached=false
Pipeline DAG (41 steps):
  [0] ReadBgzfBlocks           Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ReadBlocks
      wake: .0 → ReadBlocks Driver(0)
  [1] ReadBlocks               Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → InflateToArena
      wake: .0 → InflateToArena Pool
  [2] InflateToArena           Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → FindTemplateBoundaries
      wake: .0 → FindTemplateBoundaries Driver(0)
  [3] FindTemplateBoundaries   Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → ExtractTemplateKeys
      wake: .0 → ExtractTemplateKeys Pool
  [4] ExtractTemplateKeys      Parallel sticky=false branches=1 placement=ExcludeReader
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortTemplateRun
      wake: .0 → SortTemplateRun Driver(0)
  [5] SortTemplateRun          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather None
  [6] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [7] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Worker(3)
  [8] SpillWrite               Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [9] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [10] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [11] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [12] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [13] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [14] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [15] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → DecodeFromRecords
      .1: FixedByteBounded { limit_bytes: 6912 } None → MergeWork
      wake: .0 → DecodeFromRecords Pool, .1 → MergeWork Pool
  [16] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [17] DecodeFromRecords        Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → GroupByPosition
      wake: .0 → GroupByPosition Pool
  [18] GroupByPosition          Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → GroupAssign
      wake: .0 → GroupAssign Pool
  [19] GroupAssign              Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → JoinHalfMapped
      wake: .0 → JoinHalfMapped Pool
  [20] JoinHalfMapped           Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → GroupFinish
      wake: .0 → GroupFinish Pool
  [21] GroupFinish              Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → MiAssignGroups
      wake: .0 → MiAssignGroups Pool
  [22] MiAssignGroups           Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → TemplatesToMiGroups
      wake: .0 → TemplatesToMiGroups Pool
  [23] TemplatesToMiGroups      Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SimplexConsensus
      wake: .0 → SimplexConsensus Pool
  [24] SimplexConsensus         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → DecodeRecords
      wake: .0 → DecodeRecords Pool
  [25] DecodeRecords            Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → DecodedRecordBatchToRecordBatch
      wake: .0 → DecodedRecordBatchToRecordBatch Pool
  [26] DecodedRecordBatchToRecordBatch Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SortBuffer
      wake: .0 → SortBuffer Worker(1)
  [27] SortBuffer               Serial sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillGather
      wake: .0 → SpillGather Driver(0)
  [28] SpillGather              Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompress
      wake: .0 → SpillBlockCompress Pool
  [29] SpillBlockCompress       Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → SpillWrite
      wake: .0 → SpillWrite Worker(3)
  [30] SpillWrite               Serial sticky=true branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillReadPlanner
      wake: .0 → SpillReadPlanner Pool
  [31] SpillReadPlanner         Serial sticky=false branches=3
      .0: ByteBounded { limit_bytes: 4194304 } None → PreadSpillSlices
      .1: ByteBounded { limit_bytes: 4194304 } None → SortMerge
      .2: ByteBounded { limit_bytes: 4194304 } None → ConsolidateRuns
      wake: .0 → PreadSpillSlices Pool, .1 → SortMerge Driver(0), .2 → ConsolidateRuns Driver(1)
  [32] PreadSpillSlices         Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SortSpillDecompress
      wake: .0 → SortSpillDecompress Pool
  [33] SortSpillDecompress      Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [34] ConsolidateRuns          Detached sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } None → SpillBlockCompressConsolidation
      wake: .0 → SpillBlockCompressConsolidation Pool
  [35] SpillBlockCompressConsolidation Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteConsolidatedRun
      wake: .0 → WriteConsolidatedRun Driver(1)
  [36] WriteConsolidatedRun     Detached sticky=false branches=0 (sink)
      wake: (sink)
  [37] SortMerge                Detached sticky=false branches=2
      .0: ByteBounded { limit_bytes: 4194304 } None → BgzfCompress
      .1: FixedByteBounded { limit_bytes: 6400 } None → MergeWork
      wake: .0 → BgzfCompress Pool, .1 → MergeWork Pool
  [38] MergeWork                Parallel sticky=false branches=0 (sink)
      wake: (sink) Pool
  [39] BgzfCompress             Parallel sticky=false branches=1
      .0: ByteBounded { limit_bytes: 4194304 } ByItemOrdinal → WriteBgzfFile
      wake: .0 → WriteBgzfFile Worker(3)
  [40] WriteBgzfFile            Serial sticky=true branches=0 (sink)
      wake: (sink)
";
