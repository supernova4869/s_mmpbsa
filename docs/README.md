This document is the official documentation for the s_mmpbsa project, providing detailed project introduction, installation guides, usage methods, API references, and more.

## Building the Documentation

To build the documentation locally, you first need to install Python and Sphinx. Here are the steps to build the documentation:

### 1. Install Dependencies

First, install the Python dependencies required for building the documentation:

```bash
# Execute in the project root directory
pip install -r docs/requirements.txt
```

### 2. Build HTML Documentation

#### On Linux/Mac Systems:

```bash
cd docs
make html
```

#### On Windows Systems:

```batch
cd docs
make.bat html
```

### 3. View Documentation

After building is complete, you can find the generated HTML documentation in the `docs/_build/html` directory. Open the `index.html` file with a browser to view the complete documentation.

The Chinese manual (the `*_zh.rst` pages) is built with `make html-zh` into `docs/_build/zh/html`; open its `index_zh.html`. See [README_DOCS.md](README_DOCS.md).

## Documentation Structure

This documentation contains the following main sections:

- **Homepage**: Project overview and main feature introduction
- **Introduction**: Basic principles of the MM-PBSA method and advantages of s_mmpbsa
- **Installation**: System requirements and installation steps
- **Quick Start**: Basic usage workflow and examples
- **Usage Guide**: Detailed feature descriptions and parameter settings
- **API Documentation**: Developer reference documentation
- **FAQ**: Frequently asked questions and answers

## Contributing to Documentation

If you find errors in the documentation or have suggestions for improvement, we welcome your contributions:

1. Raise an Issue describing the problem or suggestion
2. Submit a Pull Request to fix the problem or add new content

## Contact Information

If you have any questions, please contact the project maintainer:

- Email: zhangjiaxing7137@tju.edu.cn
- QQ Group: 864191465

## License

The documentation content is published under the same License as the project.