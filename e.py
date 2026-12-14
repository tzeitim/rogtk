import rogtk
import time
import psutil

process = psutil.Process()
print('Baseline memory:', process.memory_info().rss / 1024 / 1024, 'MB')

rogtk.bam_to_parquet(
  '~/projects/lt/datain/20250716/fracture/PBC15320_20250123_jurkat_1_1.bam',
  '/tmp/test_single.parquet',
  batch_size=10000,
  limit=50000
)

print('After conversion:', process.memory_info().rss / 1024 / 1024, 'MB')
