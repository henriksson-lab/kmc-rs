#![allow(dead_code)]
#![allow(non_camel_case_types)]
#![allow(non_snake_case)]

//! Auditable Rust translation for `py_kmc_api` from `py_kmc_api.cpp.json`.

#[doc = "Original struct: Count (KMC/py_kmc_api/py_kmc_api.cpp:9)"]
#[derive(Clone, Debug, Default)]
pub struct count {
    pub value: u64,
}

#[doc = "Original struct: CountVec (KMC/py_kmc_api/py_kmc_api.cpp:14)"]
#[derive(Clone, Debug, Default)]
pub struct count_vec {
    pub value: Vec<u32>,
}

#[doc = "Original struct: LongKmerRepresentation (KMC/py_kmc_api/py_kmc_api.cpp:19)"]
#[derive(Clone, Debug, Default)]
pub struct long_kmer_representation {
    pub value: Vec<u64>,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct py_binding_class {
    pub name: &'static str,
    pub constructors: Vec<&'static str>,
    pub readwrite_fields: Vec<&'static str>,
    pub methods: Vec<&'static str>,
    pub operators: Vec<&'static str>,
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct py_kmc_api_module {
    pub name: &'static str,
    pub doc: &'static str,
    pub classes: Vec<py_binding_class>,
}

#[doc = "Original function: PYBIND11_MODULE (KMC/py_kmc_api/py_kmc_api.cpp:24)"]
pub fn pybind11_module() -> py_kmc_api_module {
    let mut module = py_kmc_api_module {
        name: "py_kmc_api",
        doc: "Python wrapper for KMC_API.",
        classes: Vec::new(),
    };
    module.classes.push(py_binding_class {
        name: "LongKmerRepresentation",
        constructors: vec!["__init__()"],
        readwrite_fields: vec!["value"],
        methods: Vec::new(),
        operators: Vec::new(),
    });
    module.classes.push(py_binding_class {
        name: "CountVec",
        constructors: vec!["__init__()"],
        readwrite_fields: vec!["value"],
        methods: Vec::new(),
        operators: Vec::new(),
    });
    module.classes.push(py_binding_class {
        name: "Count",
        constructors: vec!["__init__()"],
        readwrite_fields: vec!["value"],
        methods: Vec::new(),
        operators: Vec::new(),
    });
    module.classes.push(py_binding_class {
        name: "KMCFileInfo",
        constructors: vec!["__init__()"],
        readwrite_fields: vec![
            "kmer_length",
            "mode",
            "counter_size",
            "counter_size",
            "lut_prefix_length",
            "signature_len",
            "min_count",
            "max_count",
            "both_strands",
            "total_kmers",
        ],
        methods: Vec::new(),
        operators: Vec::new(),
    });
    module.classes.push(py_binding_class {
        name: "KmerAPI",
        constructors: vec!["__init__(length=1)", "__init__(const CKmerAPI&)"],
        readwrite_fields: Vec::new(),
        methods: vec![
            "assign",
            "get_asci_symbol",
            "get_num_symbol",
            "to_string()",
            "to_string(char*)",
            "__str__",
            "to_string(std::string&)",
            "to_long",
            "reverse",
            "get_signature",
            "from_string(const char*)",
            "from_string(const std::string&)",
        ],
        operators: vec!["==", "<"],
    });
    module.classes.push(py_binding_class {
        name: "KMCFile",
        constructors: vec!["__init__()"],
        readwrite_fields: Vec::new(),
        methods: vec![
            "OpenForRA",
            "OpenForListing",
            "ReadNextKmer",
            "Close",
            "SetMinCount",
            "GetMinCount",
            "SetMaxCount",
            "GetMaxCount",
            "GetBothStrands",
            "KmerCount",
            "KmerLength",
            "RestartListing",
            "Eof",
            "CheckKmer",
            "IsKmer",
            "ResetMinMaxCounts",
            "Info(CKMCFileInfo&)",
            "Info()",
            "GetCountersForRead",
        ],
        operators: Vec::new(),
    });
    module
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn pybind11_module_records_original_binding_surface() {
        let module = pybind11_module();
        assert_eq!(module.name, "py_kmc_api");
        assert_eq!(module.doc, "Python wrapper for KMC_API.");
        assert_eq!(
            module
                .classes
                .iter()
                .map(|class| class.name)
                .collect::<Vec<_>>(),
            [
                "LongKmerRepresentation",
                "CountVec",
                "Count",
                "KMCFileInfo",
                "KmerAPI",
                "KMCFile"
            ]
        );
        let info = module
            .classes
            .iter()
            .find(|class| class.name == "KMCFileInfo")
            .unwrap();
        assert_eq!(
            info.readwrite_fields,
            [
                "kmer_length",
                "mode",
                "counter_size",
                "counter_size",
                "lut_prefix_length",
                "signature_len",
                "min_count",
                "max_count",
                "both_strands",
                "total_kmers"
            ]
        );
        let kmer_api = module
            .classes
            .iter()
            .find(|class| class.name == "KmerAPI")
            .unwrap();
        assert_eq!(kmer_api.operators, ["==", "<"]);
        assert!(kmer_api.methods.contains(&"to_long"));
        let kmc_file = module
            .classes
            .iter()
            .find(|class| class.name == "KMCFile")
            .unwrap();
        assert!(kmc_file.methods.contains(&"GetCountersForRead"));
        assert!(kmc_file.methods.contains(&"Info()"));
    }
}
