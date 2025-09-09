# AF3 Pipeline

A Python package for preparing AlphaFold3 inputs from protein sequences.

## Features

- **Object-Oriented Design**: Clean, maintainable code structure
- **MMSeqs2 Integration**: Automated multiple sequence alignment
- **Flexible Configuration**: Environment-based or file-based configuration
- **CLI Interface**: Easy-to-use command-line tools
- **Comprehensive Logging**: Detailed logging for debugging
- **Error Handling**: Robust error handling and validation
- **Type Hints**: Full type annotation support

## Installation

### From Source
```bash
git clone https://github.com/yourusername/af3-pipeline.git
cd af3-pipeline
pip install -e .
```

### Development Installation
```bash
pip install -e ".[dev]"
```

## Quick Start

### 1. Set Environment Variables
```bash
export AF3_WORKSPACE=/path/to/your/workspace
export AF3_MODEL_DIR=/path/to/af3/weights
export AF3_TEMPLATE=/path/to/template.json
```

### 2. Prepare Sequences File
Create a JSON file with your sequences:
```json
{
  "7Z4T_A": "APVRSLNCTLRDSQQKSLVMSGPYELKALHLQGQDMEQQVVFSMSFVQGEESNDKIPVALGLKEKNLYLSCVLKDDKPTLQLESVDPKNYPKKKMEKRFVFNKIEINNKLEFESAQFPNWYISTSQAENMPVFLGGTKGGQDITDFTMQFVSS",
  "7Z4T_H": "EVQLVQSGAEVKKPGESLKISCKGSGYSFTSYWIGWVRQMPGKGLEWMGIIYPSDSDTRYSPSFQGQVTISADKSISTAYLQWSSLKASDTAMYYCARYTNWDAFDIWGQGTMVTVSS",
  "7Z4T_L": "EIVLTQSPATLSLSPGERATLSCRASQSVSSYLAWYQQKPGQAPRLLIYDASNRATGIPARFSGSGSGTDFTLTISSLEPEDFAVYYCQQRSNWMFPFGQGTKLEIK"
}
```

### 3. Run Pipeline
```bash
# Prepare AF3 input (includes MSA generation)
af3-pipeline prepare sequences.json --job-name 7Z4T --submit

# Or convert existing sequences with A3M files
af3-pipeline convert sequences.json /path/to/a3m/files --output-dir ./output

# Or just submit existing JSON
af3-pipeline submit af3_input.json --job-name my_job
```

## Programming Interface

```python
from af3_pipeline import AF3Config, MMSeqs2Client, AF3InputConverter, AF3JobManager
from af3_pipeline.models import Protein

# Setup configuration
config = AF3Config.from_env()

# Create clients
mmseqs_client = MMSeqs2Client(config)
converter = AF3InputConverter(config)
job_manager = AF3JobManager(config)

# Process sequence
sequence = "MKLLNVINFVFLMFVSSSKILG..."
msa_content = mmseqs_client.process(sequence, "protein1")

# Create protein object
protein = Protein.from_sequence_dict("1ABC_A", sequence)
protein.unpaired_msa = msa_content

# Convert to AF3 input
json_path = converter.process([protein], "my_protein")

# Submit job
result = job_manager.process(json_path, "my_job")
```

## Configuration

The package supports multiple configuration methods:

### Environment Variables
```bash
export AF3_WORKSPACE=/path/to/workspace
export AF3_MODEL_DIR=/path/to/af3/weights
export AF3_TEMPLATE=/path/to/template.json
```

### Programmatic Configuration
```python
from af3_pipeline import AF3Config
from pathlib import Path

config = AF3Config(
    workspace_dir=Path("/path/to/workspace"),
    model_dir=Path("/path/to/af3/weights"),
    template_path=Path("/path/to/template.json"),
    output_dir=Path("/path/to/output")
)
```

## Project Structure

```
af3_pipeline/
├── __init__.py              # Package initialization
├── config.py                # Configuration management
├── core/                    # Core pipeline components
│   ├── __init__.py
│   ├── base.py             # Base classes
│   ├── mmseqs.py           # MMSeqs2 client
│   ├── converter.py        # AF3 input converter
│   └── job_manager.py      # Job submission
├── models/                  # Data models
│   ├── __init__.py
│   └── protein.py          # Protein data structures
├── utils/                   # Utilities
│   ├── __init__.py
│   ├── file_handler.py     # File operations
│   └── logger.py           # Logging setup
├── cli/                     # Command-line interface
│   ├── __init__.py
│   └── main.py             # CLI implementation
└── templates/               # Template files
    └── af3_template.json    # AF3 input template
```

## Development

### Running Tests
```bash
pytest tests/
```

### Code Formatting
```bash
black af3_pipeline/
isort af3_pipeline/
```

### Type Checking
```bash
mypy af3_pipeline/
```

## License

MIT License - see LICENSE file for details.