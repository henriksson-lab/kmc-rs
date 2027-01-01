#![allow(non_camel_case_types)]
#![allow(non_snake_case)]

//! Python bindings corresponding to KMC/py_kmc_api/py_kmc_api.cpp.

#[cfg(feature = "python")]
use crate::kmc_api::*;
#[cfg(feature = "python")]
use pyo3::{
    exceptions::PyTypeError,
    prelude::*,
    pybacked::{PyBackedBytes, PyBackedStr},
    types::{PyDict, PyTuple},
};
#[cfg(feature = "python")]
use std::borrow::Cow;

#[doc = "Original struct: Count (KMC/py_kmc_api/py_kmc_api.cpp:9)"]
#[cfg_attr(
    feature = "python",
    pyclass(name = "Count", module = "py_kmc_api", get_all, set_all)
)]
#[derive(Clone, Debug, Default)]
pub struct count {
    pub value: u64,
}

#[doc = "Original struct: CountVec (KMC/py_kmc_api/py_kmc_api.cpp:14)"]
#[cfg_attr(
    feature = "python",
    pyclass(name = "CountVec", module = "py_kmc_api", get_all, set_all)
)]
#[derive(Clone, Debug, Default)]
pub struct count_vec {
    pub value: Vec<u32>,
}

#[doc = "Original struct: LongKmerRepresentation (KMC/py_kmc_api/py_kmc_api.cpp:19)"]
#[cfg_attr(
    feature = "python",
    pyclass(
        name = "LongKmerRepresentation",
        module = "py_kmc_api",
        get_all,
        set_all
    )
)]
#[derive(Clone, Debug, Default)]
pub struct long_kmer_representation {
    pub value: Vec<u64>,
}

#[cfg(feature = "python")]
#[pymethods]
impl count {
    #[new]
    fn new() -> Self {
        Self::default()
    }
}

#[cfg(feature = "python")]
#[pymethods]
impl count_vec {
    #[new]
    fn new() -> Self {
        Self::default()
    }
}

#[cfg(feature = "python")]
#[pymethods]
impl long_kmer_representation {
    #[new]
    fn new() -> Self {
        Self::default()
    }
}

#[cfg(feature = "python")]
#[pyclass(name = "KMCFileInfo", module = "py_kmc_api")]
#[derive(Default)]
struct py_kmc_file_info {
    #[pyo3(get, set)]
    kmer_length: u32,
    #[pyo3(get, set)]
    mode: u32,
    #[pyo3(get, set)]
    counter_size: u32,
    #[pyo3(get, set)]
    lut_prefix_length: u32,
    #[pyo3(get, set)]
    signature_len: u32,
    #[pyo3(get, set)]
    min_count: u32,
    #[pyo3(get, set)]
    max_count: u64,
    #[pyo3(get, set)]
    both_strands: bool,
    #[pyo3(get, set)]
    total_kmers: u64,
}

#[cfg(feature = "python")]
impl From<ckmcfile_info> for py_kmc_file_info {
    fn from(info: ckmcfile_info) -> Self {
        Self {
            kmer_length: info.kmer_length,
            mode: info.mode,
            counter_size: info.counter_size,
            lut_prefix_length: info.lut_prefix_length,
            signature_len: info.signature_len,
            min_count: info.min_count,
            max_count: info.max_count,
            both_strands: info.both_strands,
            total_kmers: info.total_kmers,
        }
    }
}

#[cfg(feature = "python")]
#[pymethods]
impl py_kmc_file_info {
    #[new]
    fn new() -> Self {
        Self::default()
    }
}

// pybind11 accepts str, bytes, and bytearray for std::string arguments.
#[cfg(feature = "python")]
#[derive(FromPyObject)]
enum py_string {
    Text(PyBackedStr),
    Bytes(PyBackedBytes),
}

#[cfg(feature = "python")]
impl py_string {
    fn as_bytes(&self) -> &[u8] {
        match self {
            Self::Text(text) => text.as_bytes(),
            Self::Bytes(bytes) => bytes,
        }
    }

    fn as_str(&self) -> PyResult<&str> {
        std::str::from_utf8(self.as_bytes())
            .map_err(|error| PyTypeError::new_err(error.to_string()))
    }

    fn as_read(&self) -> Cow<'_, str> {
        let bytes = self.as_bytes();
        if let Ok(read) = std::str::from_utf8(bytes) {
            return Cow::Borrowed(read);
        }
        // Every non-ASCII byte is an invalid nucleotide, and positions are byte-based.
        Cow::Owned(
            bytes
                .iter()
                .map(|&byte| {
                    if byte.is_ascii() {
                        char::from(byte)
                    } else {
                        'N'
                    }
                })
                .collect(),
        )
    }
}

#[cfg(feature = "python")]
#[pyclass(name = "KmerAPI", module = "py_kmc_api")]
struct py_kmer_api {
    kmer: ckmer_api,
}

#[cfg(feature = "python")]
#[derive(FromPyObject)]
enum py_kmer_constructor<'py> {
    Length(u32),
    Copy(PyRef<'py, py_kmer_api>),
}

#[cfg(feature = "python")]
#[pymethods]
impl py_kmer_api {
    #[new]
    #[pyo3(signature = (*args, **kwargs))]
    fn new(args: &Bound<'_, PyTuple>, kwargs: Option<&Bound<'_, PyDict>>) -> PyResult<Self> {
        let bad_arguments =
            || PyTypeError::new_err("KmerAPI expects an optional length or a KmerAPI");
        let kmer = match (args.len(), kwargs.filter(|kwargs| !kwargs.is_empty())) {
            (0, None) => ckmer_api_ckmer_api(1),
            (0, Some(kwargs)) if kwargs.len() == 1 => {
                let length = kwargs.get_item("length")?.ok_or_else(bad_arguments)?;
                ckmer_api_ckmer_api(length.extract()?)
            }
            (1, None) => match args.get_item(0)?.extract::<py_kmer_constructor<'_>>()? {
                py_kmer_constructor::Length(length) => ckmer_api_ckmer_api(length),
                py_kmer_constructor::Copy(original) => original.kmer.clone(),
            },
            _ => return Err(bad_arguments()),
        };
        Ok(Self { kmer })
    }

    #[pyo3(signature = (other, /))]
    fn assign<'py>(
        mut this: PyRefMut<'py, Self>,
        other: &Bound<'py, Self>,
    ) -> PyResult<PyRefMut<'py, Self>> {
        if this.as_ptr() != other.as_ptr() {
            ckmer_api_operator_assign(&mut this.kmer, &other.try_borrow()?.kmer);
        }
        Ok(this)
    }

    fn __eq__(&self, other: &Self) -> bool {
        ckmer_api_operator_equal(&self.kmer, &other.kmer)
    }

    fn __lt__(&self, other: &Self) -> bool {
        ckmer_api_operator_less(&self.kmer, &other.kmer)
    }

    #[pyo3(signature = (pos, /))]
    fn get_asci_symbol(&self, pos: u32) -> char {
        ckmer_api_get_asci_symbol(&self.kmer, pos)
    }

    #[pyo3(signature = (pos, /))]
    fn get_num_symbol(&self, pos: u32) -> u8 {
        ckmer_api_get_num_symbol(&self.kmer, pos)
    }

    #[pyo3(signature = (*output))]
    fn to_string(&self, output: &Bound<'_, PyTuple>) -> PyResult<Option<String>> {
        match output.len() {
            0 => Ok(Some(ckmer_api_to_string(&self.kmer))),
            1 => {
                // Both upstream output overloads modify a C++ temporary.
                output.get_item(0)?.extract::<py_string>()?;
                Ok(None)
            }
            _ => Err(PyTypeError::new_err(
                "to_string accepts at most one argument",
            )),
        }
    }

    fn __str__(&self) -> String {
        ckmer_api_to_string(&self.kmer)
    }

    #[pyo3(signature = (result, /))]
    fn to_long(&self, result: &mut long_kmer_representation) {
        ckmer_api_to_long(&self.kmer, &mut result.value);
    }

    fn reverse(&mut self) -> bool {
        ckmer_api_reverse(&mut self.kmer)
    }

    #[pyo3(signature = (sig_len, /))]
    fn get_signature(&self, sig_len: u32) -> u32 {
        ckmer_api_get_signature(&self.kmer, sig_len)
    }

    #[pyo3(signature = (kmer, /))]
    #[pyo3(name = "from_string")]
    fn set_from_string(&mut self, kmer: py_string) -> bool {
        let prefix = kmer
            .as_bytes()
            .split(|byte| *byte == 0)
            .next()
            .unwrap_or_default();
        std::str::from_utf8(prefix).is_ok_and(|text| ckmer_api_from_string(&mut self.kmer, text))
    }
}

#[cfg(feature = "python")]
#[pyclass(name = "KMCFile", module = "py_kmc_api")]
struct py_kmc_file {
    file: ckmcfile,
}

#[cfg(feature = "python")]
#[pymethods]
impl py_kmc_file {
    #[new]
    fn new() -> Self {
        Self {
            file: ckmcfile_ckmcfile(),
        }
    }

    #[pyo3(signature = (file_name, /))]
    fn OpenForRA(&mut self, file_name: py_string) -> PyResult<bool> {
        Ok(ckmcfile_open_for_ra(&mut self.file, file_name.as_str()?))
    }

    #[pyo3(signature = (file_name, /))]
    fn OpenForListing(&mut self, file_name: py_string) -> PyResult<bool> {
        Ok(ckmcfile_open_for_listing(
            &mut self.file,
            file_name.as_str()?,
        ))
    }

    #[pyo3(signature = (kmer, count, /))]
    fn ReadNextKmer(&mut self, kmer: &mut py_kmer_api, count: &mut count) -> PyResult<bool> {
        Ok(ckmcfile_try_read_next_kmer(
            &mut self.file,
            &mut kmer.kmer,
            &mut count.value,
        )?)
    }

    fn Close(&mut self) -> bool {
        ckmcfile_close(&mut self.file)
    }

    #[pyo3(signature = (count, /))]
    fn SetMinCount(&mut self, count: u32) -> bool {
        ckmcfile_set_min_count(&mut self.file, count)
    }

    fn GetMinCount(&self) -> u32 {
        ckmcfile_get_min_count(&self.file)
    }

    #[pyo3(signature = (count, /))]
    fn SetMaxCount(&mut self, count: u32) -> bool {
        ckmcfile_set_max_count(&mut self.file, count)
    }

    fn GetMaxCount(&self) -> u64 {
        ckmcfile_get_max_count(&self.file)
    }

    fn GetBothStrands(&self) -> bool {
        ckmcfile_get_both_strands(&self.file)
    }

    fn KmerCount(&mut self) -> PyResult<u64> {
        Ok(ckmcfile_try_kmer_count(&mut self.file)?)
    }

    fn KmerLength(&self) -> u32 {
        ckmcfile_kmer_length(&self.file)
    }

    fn RestartListing(&mut self) -> bool {
        ckmcfile_restart_listing(&mut self.file)
    }

    fn Eof(&self) -> bool {
        ckmcfile_eof(&self.file)
    }

    #[pyo3(signature = (kmer, count, /))]
    fn CheckKmer(&self, kmer: &py_kmer_api, count: &mut count) -> bool {
        ckmcfile_check_kmer_1fb8c5b3(&self.file, &kmer.kmer, &mut count.value)
    }

    #[pyo3(signature = (kmer, /))]
    fn IsKmer(&self, kmer: &py_kmer_api) -> bool {
        ckmcfile_is_kmer(&self.file, &kmer.kmer)
    }

    fn ResetMinMaxCounts(&mut self) {
        ckmcfile_reset_min_max_counts(&mut self.file);
    }

    #[pyo3(signature = (*output))]
    fn Info<'py>(&self, output: &Bound<'py, PyTuple>) -> PyResult<Bound<'py, PyAny>> {
        let py = output.py();
        let mut info = ckmcfile_info::default();
        match output.len() {
            0 => {
                ckmcfile_info_6c4f9571(&self.file, &mut info);
                Ok(Bound::new(py, py_kmc_file_info::from(info))?.into_any())
            }
            1 => {
                let mut output = output
                    .get_item(0)?
                    .extract::<PyRefMut<'_, py_kmc_file_info>>()?;
                let is_open = ckmcfile_info_6c4f9571(&self.file, &mut info);
                if is_open {
                    *output = info.into();
                }
                Ok(is_open.into_pyobject(py)?.to_owned().into_any())
            }
            _ => Err(PyTypeError::new_err("Info accepts at most one argument")),
        }
    }

    #[pyo3(signature = (read, counters, /))]
    fn GetCountersForRead(&self, read: py_string, counters: &mut count_vec) -> bool {
        ckmcfile_get_counters_for_read(&self.file, &read.as_read(), &mut counters.value)
    }
}

#[doc = "Original function: PYBIND11_MODULE (KMC/py_kmc_api/py_kmc_api.cpp:24)"]
#[cfg(feature = "python")]
#[pymodule(name = "py_kmc_api")]
fn pybind11_module(module: &Bound<'_, PyModule>) -> PyResult<()> {
    module.setattr("__doc__", "Python wrapper for KMC_API.")?;
    module.add_class::<long_kmer_representation>()?;
    module.add_class::<count_vec>()?;
    module.add_class::<count>()?;
    module.add_class::<py_kmc_file_info>()?;
    module.add_class::<py_kmer_api>()?;
    module.add_class::<py_kmc_file>()?;
    Ok(())
}
