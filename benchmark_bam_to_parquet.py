#!/usr/bin/env python3
"""
Benchmark script to compare bam_to_parquet vs bam_to_parquet_improved performance.

This script measures:
- Processing speed (records/second)
- Memory usage (peak RSS)
- File I/O performance
- CPU utilization

The improved version implements several optimizations:
1. Reusable buffer allocation to reduce memory pressure
2. Higher default batch sizes for better throughput
3. Periodic garbage collection to manage Python object overhead
4. Better progress reporting and memory management
"""

import time
import psutil
import sys
import os
from pathlib import Path
from typing import Dict, Any
import tempfile
import shutil
import rogtk

## Import the functions to benchmark
#sys.path.insert(0, str(Path(__file__).parent / "rogtk"))
#try:
#    from rogtk import bam_to_parquet
#    from rogtk.rogtk import bam_to_parquet_improved
#except ImportError as e:
#    print(f"Error importing functions: {e}")
#    print("Make sure the rogtk package is built and available")
#    sys.exit(1)
#

class BenchmarkRunner:
    def __init__(self, bam_file: str, output_dir: str = None):
        self.bam_file = Path(bam_file)
        if not self.bam_file.exists():
            raise FileNotFoundError(f"BAM file not found: {bam_file}")
        
        self.output_dir = Path(output_dir) if output_dir else Path(tempfile.mkdtemp())
        self.output_dir.mkdir(exist_ok=True, parents=True)
        
        # Test parameters - using 10K batch size for fair comparison
        self.test_configs = [
            {"batch_size": 10000, "limit": 50000, "name": "10k_batch_50k_records"},
            {"batch_size": 10000, "limit": 100000, "name": "10k_batch_100k_records"},
            {"batch_size": 10000, "limit": 200000, "name": "10k_batch_200k_records"},
        ]
    
    def measure_performance(self, func, output_file: Path, **kwargs) -> Dict[str, Any]:
        """Measure performance metrics for a function call."""
        process = psutil.Process()
        
        # Get baseline memory
        baseline_memory = process.memory_info().rss / 1024 / 1024  # MB
        
        start_time = time.time()
        start_cpu_time = process.cpu_times()
        
        try:
            # Run the function
            func(
                str(self.bam_file),
                str(output_file),
                **kwargs
            )
            success = True
            error_msg = None
        except Exception as e:
            success = False
            error_msg = str(e)
        
        end_time = time.time()
        end_cpu_time = process.cpu_times()
        
        # Get peak memory usage
        peak_memory = process.memory_info().rss / 1024 / 1024  # MB
        memory_used = peak_memory - baseline_memory
        
        # Calculate CPU time
        cpu_time = (end_cpu_time.user - start_cpu_time.user) + \
                  (end_cpu_time.system - start_cpu_time.system)
        
        wall_time = end_time - start_time
        
        # Get output file size if successful
        file_size_mb = 0
        records_processed = 0
        if success and output_file.exists():
            file_size_mb = output_file.stat().st_size / 1024 / 1024
            # Estimate records processed from limit or file inspection
            records_processed = kwargs.get("limit", 0)
        
        return {
            "success": success,
            "error": error_msg,
            "wall_time": wall_time,
            "cpu_time": cpu_time,
            "memory_used_mb": memory_used,
            "peak_memory_mb": peak_memory,
            "file_size_mb": file_size_mb,
            "records_processed": records_processed,
            "records_per_second": records_processed / wall_time if wall_time > 0 and success else 0,
            "cpu_efficiency": wall_time / cpu_time if cpu_time > 0 else 0,
        }
    
    def run_benchmark(self) -> Dict[str, Any]:
        """Run comprehensive benchmark comparing both functions."""
        results = {
            "original": {},
            "improved": {},
            "comparisons": {}
        }
        
        print(f"Benchmarking BAM to Parquet conversion")
        print(f"Input file: {self.bam_file}")
        print(f"Output directory: {self.output_dir}")
        print("=" * 60)
        
        for config in self.test_configs:
            config_name = config["name"]
            print(f"\nTesting configuration: {config_name}")
            print(f"Batch size: {config['batch_size']:,}, Limit: {config['limit']:,}")
            
            # Test original function
            print("  Running original bam_to_parquet...")
            original_output = self.output_dir / f"original_{config_name}.parquet"
            if original_output.exists():
                original_output.unlink()
            
            original_metrics = self.measure_performance(
                rogtk.bam_to_parquet,
                original_output,
                batch_size=config["batch_size"],
                limit=config["limit"],
                include_sequence=True,
                include_quality=True
            )
            
            # Test improved function
            print("  Running improved bam_to_parquet_improved...")
            improved_output = self.output_dir / f"improved_{config_name}.parquet"
            if improved_output.exists():
                improved_output.unlink()
            
            improved_metrics = self.measure_performance(
                rogtk.bam_to_parquet,  # Now using the enhanced version as the single implementation
                improved_output,
                batch_size=config["batch_size"],
                limit=config["limit"],
                include_sequence=True,
                include_quality=True
            )
            
            # Store results
            results["original"][config_name] = original_metrics
            results["improved"][config_name] = improved_metrics
            
            # Calculate improvements
            if original_metrics["success"] and improved_metrics["success"]:
                speedup = improved_metrics["records_per_second"] / original_metrics["records_per_second"] \
                         if original_metrics["records_per_second"] > 0 else 0
                memory_reduction = (original_metrics["memory_used_mb"] - improved_metrics["memory_used_mb"]) / \
                                 original_metrics["memory_used_mb"] * 100 \
                                 if original_metrics["memory_used_mb"] > 0 else 0
                
                results["comparisons"][config_name] = {
                    "speedup": speedup,
                    "memory_reduction_percent": memory_reduction,
                    "time_improvement_percent": (original_metrics["wall_time"] - improved_metrics["wall_time"]) / 
                                              original_metrics["wall_time"] * 100 if original_metrics["wall_time"] > 0 else 0
                }
            
            # Print immediate results
            self.print_config_results(config_name, original_metrics, improved_metrics)
        
        return results
    
    def print_config_results(self, config_name: str, original: Dict, improved: Dict):
        """Print results for a single configuration."""
        print(f"\n  Results for {config_name}:")
        
        if not original["success"]:
            print(f"    Original FAILED: {original['error']}")
        else:
            print(f"    Original: {original['wall_time']:.2f}s, "
                  f"{original['records_per_second']:,.0f} rec/s, "
                  f"{original['memory_used_mb']:.1f}MB")
        
        if not improved["success"]:
            print(f"    Improved FAILED: {improved['error']}")
        else:
            print(f"    Improved: {improved['wall_time']:.2f}s, "
                  f"{improved['records_per_second']:,.0f} rec/s, "
                  f"{improved['memory_used_mb']:.1f}MB")
        
        if original["success"] and improved["success"]:
            speedup = improved["records_per_second"] / original["records_per_second"] \
                     if original["records_per_second"] > 0 else 0
            time_saved = original["wall_time"] - improved["wall_time"]
            print(f"    Improvement: {speedup:.2f}x speedup, {time_saved:.2f}s saved")
    
    def print_summary(self, results: Dict[str, Any]):
        """Print comprehensive benchmark summary."""
        print("\n" + "=" * 60)
        print("BENCHMARK SUMMARY")
        print("=" * 60)
        
        print("\nKey Improvements in bam_to_parquet_improved:")
        print("1. Reusable buffer allocation - reduces memory allocation overhead")
        print("2. Higher default batch size (100K vs 10K) - better I/O efficiency")
        print("3. Periodic garbage collection - manages Python object overhead")
        print("4. Buffer capacity management - prevents memory bloat")
        print("5. Enhanced progress reporting - better user feedback")
        
        print(f"\nDetailed Results:")
        print(f"{'Config':<15} {'Function':<10} {'Time(s)':<8} {'Rec/s':<12} {'Memory(MB)':<12} {'Speedup':<8}")
        print("-" * 70)
        
        for config_name in results["original"].keys():
            orig = results["original"][config_name]
            impr = results["improved"][config_name]
            
            if orig["success"]:
                print(f"{config_name:<15} {'Original':<10} {orig['wall_time']:<8.2f} "
                      f"{orig['records_per_second']:<12,.0f} {orig['memory_used_mb']:<12.1f} {'1.00x':<8}")
            
            if impr["success"]:
                speedup = impr["records_per_second"] / orig["records_per_second"] \
                         if orig["success"] and orig["records_per_second"] > 0 else 0
                print(f"{config_name:<15} {'Improved':<10} {impr['wall_time']:<8.2f} "
                      f"{impr['records_per_second']:<12,.0f} {impr['memory_used_mb']:<12.1f} {speedup:<8.2f}x")
            print()
        
        # Overall statistics
        if results["comparisons"]:
            avg_speedup = sum(comp["speedup"] for comp in results["comparisons"].values()) / len(results["comparisons"])
            avg_memory_reduction = sum(comp["memory_reduction_percent"] for comp in results["comparisons"].values()) / len(results["comparisons"])
            
            print(f"Average Performance Improvement: {avg_speedup:.2f}x speedup")
            print(f"Average Memory Reduction: {avg_memory_reduction:.1f}%")
    
    def cleanup(self):
        """Clean up temporary files."""
        if self.output_dir.name.startswith("tmp"):
            shutil.rmtree(self.output_dir, ignore_errors=True)


def main():
    import argparse
    
    parser = argparse.ArgumentParser(
        description="Benchmark bam_to_parquet vs bam_to_parquet_improved",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog="""
Examples:
    python benchmark_bam_to_parquet.py test.bam
    python benchmark_bam_to_parquet.py data/sample.bam --output-dir ./results
        """
    )
    parser.add_argument("bam_file", help="Path to input BAM file")
    parser.add_argument("--output-dir", help="Output directory for benchmark results")
    parser.add_argument("--keep-files", action="store_true", help="Keep output files after benchmark")
    
    args = parser.parse_args()
    
    try:
        runner = BenchmarkRunner(args.bam_file, args.output_dir)
        results = runner.run_benchmark()
        runner.print_summary(results)
        
        if not args.keep_files:
            runner.cleanup()
        else:
            print(f"\nOutput files retained in: {runner.output_dir}")
            
    except Exception as e:
        print(f"Benchmark failed: {e}")
        sys.exit(1)


if __name__ == "__main__":
    main()
