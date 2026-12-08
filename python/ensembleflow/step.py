import argparse
import logging
import os
import sys

from ensembleflow import utils

logger = logging.getLogger(__name__)


class PipelineStep:
    """Base class for pipeline steps."""

    def add_arguments(self, parser: argparse.ArgumentParser) -> None:
        pass

    def check_required_files(self, system_dir: str, args: argparse.Namespace) -> bool:
        return utils.system_data_present(system_dir)

    def setup_output(
        self,
        system_dir: str,
        output_dir: str,
        args: argparse.Namespace,
    ) -> dict:
        os.makedirs(output_dir, exist_ok=True)
        system_data = dict(utils.get_system_data(system_dir))
        utils.dump_system_data(output_dir, system_data)
        utils.copy_pdb_files(system_dir, output_dir)
        utils.move_log_file(system_dir, output_dir)
        return system_data

    def run(
        self,
        system_dir: str,
        output_dir: str,
        config: dict,
        args: argparse.Namespace,
    ) -> None:
        raise NotImplementedError

    def execute(self) -> None:
        root_logger = logging.getLogger()
        root_logger.setLevel(logging.INFO)
        handler = logging.StreamHandler(sys.stdout)
        handler.setFormatter(logging.Formatter("%(levelname)s: %(message)s"))
        root_logger.addHandler(handler)

        parser = argparse.ArgumentParser()
        parser.add_argument(
            "--system_dir",
            help="Directory containing all necessary system files",
            required=True,
        )
        parser.add_argument(
            "--output_dir",
            help="Output directory",
            required=True,
        )
        parser.add_argument(
            "--mdconfig",
            help="Path to the MD configuration YAML file.",
            required=True,
        )
        self.add_arguments(parser)
        args = parser.parse_args()

        if not os.path.exists(args.system_dir):
            raise FileNotFoundError(f"Input directory not found: {args.system_dir}")

        config = utils.load_md_config(args.mdconfig)

        self.setup_output(args.system_dir, args.output_dir, args)

        if not self.check_required_files(args.system_dir, args):
            logger.warning("Skipping, since missing required files!")
            return

        self.run(args.system_dir, args.output_dir, config, args)
