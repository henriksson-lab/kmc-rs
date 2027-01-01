use std::io::Write;

pub fn run(main: fn(&[String]) -> i32) -> i32 {
    match std::env::args_os()
        .map(|arg| arg.into_string())
        .collect::<Result<Vec<_>, _>>()
    {
        Ok(args) => main(&args),
        Err(arg) => {
            let _ = writeln!(
                std::io::stderr().lock(),
                "Error: argument is not UTF-8: {arg:?}"
            );
            1
        }
    }
}
