from setuptools import setup, find_packages

setup(
    name="biodatafetch",
    version="1.0.0",
    author="ntry2",
    description="A Python library for rapidly downloading standardized datasets from massive Biological Databases (GEO, SRA, ArrayExpress, TG-GATEs, Expression Atlas, LINCS, DILImap).",
    long_description=open('README.md').read(),
    long_description_content_type="text/markdown",
    url="https://github.com/ntry2/BioDataFetch",
    packages=find_packages(),
    classifiers=[
        "Programming Language :: Python :: 3",
        "License :: OSI Approved :: MIT License",
        "Operating System :: OS Independent",
        "Intended Audience :: Science/Research",
        "Topic :: Scientific/Engineering :: Bio-Informatics",
    ],
    python_requires='>=3.8',
    install_requires=[
        "biopython",
        "pandas",
        "requests",
        "pytest"
    ],
)
